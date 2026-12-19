#!/usr/bin/env python3
"""Exact algebra checks for PC-90297. Run with Python 3, without -O.

All rational functions below have formal variables. Equality is coefficientwise
after multiplication by the denominators, with no random evaluations. The
inequalities, characteristic arguments and ODE convergence are human proofs.
"""
import sys
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Please run without -O or -OO.")


# Sparse polynomials over Q. A monomial is a sorted tuple of variable names
# with repetitions. Remove exact zeros to make coefficient comparisons unique.
def plus(a, b):
    out = a.copy()
    for key, value in b.items():
        out[key] = out.get(key, 0) + value
    return {k: v for k, v in out.items() if v}


def times(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            key = tuple(sorted(ka + kb))
            out[key] = out.get(key, 0) + va * vb
    return {k: v for k, v in out.items() if v}


def partial(poly, name):
    out = {}
    for key, value in poly.items():
        power = key.count(name)
        if power:
            i = key.index(name)
            out[key[:i] + key[i + 1:]] = power * value
    return out


ONE = {(): Q(1)}


class Rat:
    def __init__(self, num, den=ONE):
        if not den:
            raise ZeroDivisionError("zero polynomial denominator")
        self.n = num
        self.d = den

    def __add__(self, other):
        other = rat(other)
        return Rat(plus(times(self.n, other.d), times(self.d, other.n)),
                   times(self.d, other.d))

    __radd__ = __add__

    def __neg__(self):
        return Rat({k: -v for k, v in self.n.items()}, self.d)

    def __sub__(self, other):
        return self + (-rat(other))

    def __rsub__(self, other):
        return rat(other) + (-self)

    def __mul__(self, other):
        other = rat(other)
        return Rat(times(self.n, other.n), times(self.d, other.d))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = rat(other)
        return self * Rat(other.d, other.n)

    def __rtruediv__(self, other):
        return rat(other) / self

    def __pow__(self, exponent):
        if not isinstance(exponent, int) or exponent < 0:
            raise ValueError("only nonnegative integer powers")
        result = rat(1)
        for _ in range(exponent):
            result = result * self
        return result

    def diff(self, name):
        n, d = Rat(self.n), Rat(self.d)
        return (Rat(partial(self.n, name)) * d - n * Rat(partial(self.d, name))) / d**2


def rat(x):
    if isinstance(x, Rat):
        return x
    if not isinstance(x, (int, Q)):
        raise TypeError("expected an exact constant")
    return Rat({(): Q(x)} if x else {})


def symbols(names):
    return [Rat({(name,): Q(1)}) for name in names.split()]


class Mismatch(Exception):
    pass


def equal(label, actual, expected):
    if (rat(actual) - expected).n:
        raise Mismatch(label)


def negative(label, wrong, expected):
    try:
        equal(label, wrong, expected)
    except Mismatch:
        print("EXPECTED FAIL (negative control) - " + label)
        return
    raise RuntimeError("negative control unexpectedly passed: " + label)


def check_transport():
    r, w, ell, E, lapse, b, lt, lr, ur = symbols("r w ell E lapse b lt lr ur")
    # b = exp(-lambda), lapse = exp(mu), p = w/b.
    C = lapse * b
    rd = C * w / E
    wd = -lt*w + C*(ell/(r**3*E) - ur*E)
    pd = (wd + w*(lt + lr*rd))/b
    p = w/b
    # Partial derivatives of lapse * sqrt(1 + ell/r^2 + b^2*p^2).
    Hr = lapse*(ur*E + (-ell/r**3 - lr*b**2*p**2)/E)
    Hp = lapse*b**2*p/E
    equal("canonical radial velocity", rd, Hp)
    equal("canonical force", pd, -Hr)
    Ed = (w*wd - ell*rd/r**3)/E
    equal("static energy integral with time correction",
          Ed + ur*rd*E, -lt*w**2/E)
    # At fixed r, ell, E^2 - w^2 = 1+ell/r^2 gives strict monotonicity.
    equal("normalized velocity derivative times E^3",
          (1/E - w**2/E**3)*E**3, E**2-w**2)
    a, c, alpha, beta, U, V, D, W = symbols("a c alpha beta U V D W")
    K0 = U*(1+ell/r**2) + W*p**2
    K1 = V*(1+ell/r**2) + D*W*p**2
    equal("edge energy elimination", K1-D*K0, (V-D*U)*(1+ell/r**2))
    ratio = (alpha-beta*r**2)/(a-c*r**2)
    equal("derivative of edge ratio", ratio.diff("r"),
          2*r*(c*alpha-a*beta)/(a-c*r**2)**2)
    print("PASS - frozen-field algebra and canonical transport")


def check_moving_profile():
    r, ell, n, lt, C, ur = symbols("r ell n lt C ur")
    # nu = w / sqrt(1+ell/r^2). Multiply the nu equation by sqrt(1+nu^2).
    gamma = ell/(r*(r**2+ell))
    q = 1+n**2
    equal("normalized force", C*(ell/(r**3*(1+ell/r**2))-ur*q)+C*n**2*gamma,
          C*(gamma-ur)*q)
    St, Ss, Nt, Ns, Nu, G = symbols("St Ss Nt Ns Nu G")
    d = -St/Ss
    v = C*n/Ss
    x2 = (-lt*n-Nt-Ns*d)/Nu
    z2 = (C*G*q-Ns*v)/Nu
    equal("rational position component", St+Ss*d, 0)
    equal("radical position component", Ss*v, C*n)
    equal("rational momentum component", Nt+Ns*d+Nu*x2, -lt*n)
    equal("radical momentum component", Ns*v+Nu*z2, C*G*q)
    m, c = symbols("m c")
    equal("polynomial pair identity", (1+n**2)*(1+m**2)-(c+n*m)**2,
          n**2+m**2-2*c*n*m+1-c**2)
    equal("angular pole decomposition", gamma-ur, 1/r-r/(r**2+ell)-ur)
    print("PASS - moving-profile transport and polynomial pair identity")


def check_reflection():
    t, h, j, k, r, z, m, kt = symbols("t h j k r z m kt")
    # Rational parametrization t=exp(beta) enforces cosh^2-sinh^2=1.
    c = (t+1/t)/2
    s = (t-1/t)/2
    H = c**2*h-2*c*s*j+s**2*k
    K = s**2*h-2*c*s*j+c**2*k
    J = (c**2+s**2)*j-c*s*(h+k)
    equal("frame trace", H-K, h-k)
    equal("boosted mass derivative", z*(c*h-s*j), z*(c*H+s*J))
    DD = -m/r**2-k/r
    DB = j/r
    BB = m/r**2-h/r
    equal("boosted Hessian UU", c**2*DD+2*c*s*DB+s**2*BB, -m/r**2-K/r)
    equal("boosted Hessian VV", s**2*DD+2*c*s*DB+c**2*BB, m/r**2-H/r)
    equal("boosted Hessian UV", c*s*(DD+BB)+(c**2+s**2)*DB, J/r)
    # Angular equation: K_frame is the negative angular left side
    # plus q(mu_r-lambda_r)/r.
    equal("radial curvature", -2*kt/r**2 + (2*m/r+k-h)/r**2,
          2*m/r**3-(H-K+2*kt)/r**2)
    print("PASS - Lorentz moments, mass derivative and boosted Hessian")

    a, b, u, v, ell, Z = symbols("a b u v ell Z")
    gamma = ell/(r*(r**2+ell))
    delta = ell*v/r**3 - a*(1+ell/r**2)
    equal("even transport", -2*gamma*u*Z+(gamma*u-b)*2*Z, -2*b*Z)
    equal("odd transport", -2*gamma*v*Z+(gamma*v-a)*2*(Z+1+ell/r**2),
          2*(delta-a*Z))
    Ua, Vb, D, UD = symbols("Ua Vb D UD")
    UZ = -2*b*Z
    VZ = 2*D-2*a*Z
    bracket = (2*UD-2*Ua*Z-2*a*UZ) - (-2*Vb*Z-2*b*VZ)
    equal("level-graph bracket", bracket-a*UZ+b*VZ,
          2*((Vb-Ua)*Z+UD+3*b*D))
    Udelta = delta.diff("r")*u + delta.diff("a")*Ua + delta.diff("v")*a*u
    equal("angular coefficients", Udelta+3*b*delta,
          -(1+ell/r**2)*(Ua+3*a*b)+3*ell/r**3*(a*u-v*u/r+b*v))
    print("PASS - reflection split, level-graph bracket and angular constraint")

    g, = symbols("g")
    a = g*v
    b = u*(1/r-g)
    Ug = -3*b*g-g**2*u
    Vg = v*(g/r-2*g**2)
    Uu = a*v-m/r**2-k/r
    Vv = b*u+m/r**2-h/r
    Vu = b*v
    Uv = a*u
    Ub = b.diff("u")*Uu+b.diff("r")*u+b.diff("g")*Ug
    Vb = b.diff("u")*Vu+b.diff("r")*v+b.diff("g")*Vg
    Va = v*Vg+g*Vv
    equal("Vb equation", Vb, -3*a*b)
    equal("Ua equation", v*Ug+g*Uv, -3*a*b)
    geom = Ub-Va-a**2+b**2
    equal("curvature reduced", geom, -m/r**3-k/r**2+g*(h+k)/r)
    matter = 2*m/r**3-(h-k+2*kt)/r**2
    edge = h-2*k+2*kt+r*g*(h+k)-3*m/r
    equal("edge identity (E)", r**2*(geom-matter), edge)
    negative("missing second radial pressure in (E)", r**2*(geom-matter), edge+k)
    invariant = r*g/u**2
    equal("outward first integral", invariant.diff("r")*v+
          invariant.diff("g")*Vg+invariant.diff("u")*Vu, 0)
    print("PASS - curvature reduction, edge identity and outward first integral")


def check_virial():
    r, z, h, k, j, kt, A, om = symbols("r z h k j kt A om")
    q = z**2
    m = r*(1-q)/2
    C = A*q
    ur = (m/r+k)/(r*q)
    lr = (h-m/r)/(r*q)
    Ar = A*(ur+lr)
    equal("radial A equation", Ar, A*(h+k)/(r*q))
    equal("virial radial flux", r**2*C*ur, A*(m+r*k))
    lt = -A*j/r
    equal("angular time primitive", r**2*lt/C, -r*j/q)
    equal("mass flux", r*q*lt, -C*j)
    # Substitute the angular equation into d_r(r^2 C mu_r).
    # V = exp(-2mu) * (lambda_tt + lambda_t*(lambda_t-mu_t)).
    V, = symbols("V")
    urr = (2*kt/r**2 + V)/q - (ur-lr)*(ur+1/r)
    raw = 2*r*C*ur + r**2*C*((ur-lr)*ur+urr)
    equal("angular divergence (4)", raw, A*(h+k+2*kt)+r**2*A*V)
    G = r*z*(1-z)
    # At fixed m, dz/dr = m/(zr^2). At fixed r, dz/dm = -1/(zr).
    Gm = -G.diff("z")/(r*z)
    Gr = G.diff("r") + G.diff("z")*m/(z*r**2)
    equal("G_m", Gm, 2-1/z)
    geom = (1-z)**2/(2*z)
    equal("G_r", Gr, geom)
    product = Ar*G + A*(Gr+h*Gm)
    equal("G identity (5)", product, A*(h+geom+(1-z)*k/z))
    remainder = (1+om)*product - A*(h+k+2*kt)
    equal("local deficit (6)", remainder,
          A*(om*h-k-2*kt+(1+om)*(geom+(1-z)*k/z)))
    I = r*j/q
    speed = C*j/h
    stress = A*r*(k-j**2/h)
    equal("transport through mass level (8)", A*r*k-speed*I, stress)
    negative("reversed moving-boundary sign", A*r*k+speed*I, stress)
    mt = -C*j
    equal("motion cost (12)", A*(1-z)*j**2/(z*h),
          (1-z)*mt**2/(A*z**5*h))
    negative("z^4 replacing z^5 in motion cost", (1-z)*mt**2/(A*z**4*h),
             A*(1-z)*j**2/(z*h))
    print("PASS - angular divergence, local remainder, moving flux and motion weight")


def check_compactness():
    z, om, a, s = symbols("z om a s")
    H = (1+om)*2*z/(1+z)-1
    equal("H factorization", (1-z**2)*H/2,
          (1+om)*z*(1-z)-(1-z**2)/2)
    Hx = -H.diff("z")/(2*z)
    Hxx = -Hx.diff("z")/(2*z)
    equal("H derivative", Hx, -(1+om)/(z*(1+z)**2))
    equal("H concavity", Hxx, -(1+om)*(1+3*z)/(2*z**3*(1+z)**3))
    d = 1/(1+2*om)
    equal("critical compactness", (1+om)*2*d/(1+d)-1, 0)
    equal("tortoise derivative", 1+2*a/(s-2*a), 1/(1-2*a/s))
    equal("geometric estimate", (1-z)-(1-z**2)/2, (1-z)**2/2)
    P2, v2, w = symbols("P2 v2 w")
    equal("speed slack", P2/(1+P2)-v2/(1+v2),
          (P2-v2)/((1+P2)*(1+v2)))
    equal("tangential slack", P2-v2+w**2, P2-(v2-w**2))
    # Integral of pi*(u-w^2) from -sqrt(u) to sqrt(u), dropping pi.
    t, = symbols("t")
    prim = t**2*w-w**3/3
    equal("cap integrand", prim.diff("w"), t**2-w**2)
    equal("cap volume / pi", 2*(t**3-t**3/3), 4*t**3/3)
    equal("power for a radial and velocity collar", 1/(1+Q(3, 2)), Q(2, 5))
    print("PASS - compactness derivatives, travel coordinate and collar power 2/5")


def integrate(poly, name, lower, upper):
    if poly.d != ONE:
        raise ValueError("definite integral requires a polynomial")
    total = rat(0)
    for key, coeff in poly.n.items():
        degree = key.count(name) + 1
        rest = tuple(s for s in key if s != name)
        total += Rat({rest: coeff/degree}) * (rat(upper)**degree - rat(lower)**degree)
    return total


def check_shell():
    xi, v = symbols("xi v")
    W = v**2*(1-xi**2-v)**2
    angular = integrate(W, "v", 0, 1-xi**2)
    equal("first moment integral", angular, (1-xi**2)**5/30)
    mass = integrate(angular, "xi", -1, 1)
    radial = integrate(angular*xi**2, "xi", -1, 1)
    ratio = radial/mass
    equal("pressure moment", ratio, Q(1, 13))
    # Two positive-part squares and dw d(ell) with powers 1/2 and 1.
    n = 2+2+Q(1, 2)+1
    equal("density power", n, Q(11, 2))
    equal("pressure coefficient", 2*ratio, 1/(n+1))
    equal("supremum power", 4-(n+1), -Q(5, 2))
    equal("finite exit integrability exponent", n/(n+1), Q(11, 13))
    negative("omitted radial Jacobian in shell pressure", 2*ratio, 1/(n+1-Q(1, 2)))
    z, om = symbols("z om")
    m = (1-z**2)/2
    K = (1+om)*z*(1-z)-m
    equal("limiting shell ODE", -K.diff("z")/z, om-(m+K)/z**2)
    equal("shell factorization", K, (1-z)*((1+2*om)*z-1)/2)
    d = 1/(1+2*om)
    equal("transverse exit", om-(1-d**2)/(2*d**2), -om*(1+2*om))
    P2, = symbols("P2")
    zexit = 1/(1+2*P2/(1+P2))
    equal("unit-radius thin-shell formula", P2*(3*zexit-1), 1-zexit)
    print("PASS - exact shell moments, scaling, limiting ODE and transverse exit")

    r, ell, w, E, ur, h, k, kt, A = symbols("r ell w E ur h k kt A")
    # Static integration by parts: k' has weight
    # w^2 * d_r(1/E) + d_w[w*(ell/(r^3 E)-mu_r*E)].
    force_weight = w*(ell/(r**3*E)-ur*E)
    w_derivative = force_weight.diff("w")+force_weight.diff("E")*w/E
    equal("TOV integrand", w**2*ell/(r**3*E**3) + w_derivative,
          ell/(r**3*E) - ur*(E+w**2/E))
    mr = r*(1-z**2)/2
    mu_r = (mr/r+k)/(r*z**2)
    kr = -(h+k)*mu_r+2*kt/r
    Ar = A*(h+k)/(r*z**2)
    equal("static angular equation", Ar*(mr+r*k)+A*(h+k+r*kr),
          A*(h+k+2*kt))
    print("PASS - static transport moment and remaining Einstein equation")


def main():
    check_transport()
    check_moving_profile()
    check_reflection()
    check_virial()
    check_compactness()
    check_shell()
    print("PASS - all exact algebra checks, 4 incorrect variants rejected")
    print("Scope: formal identities only. The analytic proof is in proof.md.")


if __name__ == "__main__":
    main()

