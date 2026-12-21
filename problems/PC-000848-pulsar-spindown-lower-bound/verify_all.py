#!/usr/bin/env python3
"""Exact finite checks for the PC-848 proof. No inputs or external packages."""
import sys
from fractions import Fraction as F
from math import comb

if sys.flags.optimize:
    raise SystemExit("Refusing optimized execution. Run python3 verify_all.py")


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


class Poly:
    """Sparse rational polynomials. Monomials are sorted tuples of names."""

    def __init__(self, value):
        if isinstance(value, dict):
            self.c = {a: F(v) for a, v in value.items() if v}
        elif isinstance(value, str):
            self.c = {(value,): F(1)}
        else:
            self.c = {(): F(value)} if value else {}

    def __add__(self, other):
        out = self.c.copy()
        for a, v in poly(other).c.items():
            out[a] = out.get(a, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({a: -v for a, v in self.c.items()})

    def __sub__(self, other):
        return self + (-poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = {}
        for a, v in self.c.items():
            for b, w in poly(other).c.items():
                ab = tuple(sorted(a + b))
                out[ab] = out.get(ab, 0) + v * w
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self * (1 / F(n))

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "polynomial power")
        out = Poly(1)
        for _ in range(n):
            out *= self
        return out

    def diff(self, name):
        out = {}
        for a, v in self.c.items():
            if name in a:
                k = a.index(name)
                out[a[:k] + a[k+1:]] = a.count(name) * v
        return Poly(out)

    def subst(self, **values):
        result = Poly(0)
        for a, v in self.c.items():
            term = Poly(v)
            for name in a:
                term *= values.get(name, Poly(name))
            result += term
        return result


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


def variables(names):
    return tuple(map(Poly, names.split()))


def equal(lhs, rhs, label):
    residual = (poly(lhs) - rhs).c
    require(not residual, f"{label}, nonzero coefficients {residual}")


def nonnegative(expr, label, lo=0, hi=1, degree=6):
    """Exact Bernstein coefficients on a closed interval of t."""
    u = Poly("u")
    p = poly(expr).subst(t=lo + (hi-lo)*u)
    require(all(set(m) <= {"u"} and len(m) <= degree for m in p.c),
            f"{label}, wrong degree or variable")
    for j in range(degree + 1):
        b = sum(v * F(comb(j, len(m)), comb(degree, len(m)))
                for m, v in p.c.items() if len(m) <= j)
        require(b >= 0, f"{label}, Bernstein coefficient {j} is {b}")


def check_stress():
    # Formal derivatives with first and second derivatives of psi independent.
    q, dq, a, b, c, d, e, V, src, W = variables("q dq a b c d e V src W")
    # W = V/x, src = AA'/x.  The potential derivative is src*grad(psi)-W e_x.
    def dx(p):
        return (dq*p.diff("q") + c*p.diff("a") + d*p.diff("b")
                + (src*a-W)*p.diff("V"))

    def dz(p):
        return d*p.diff("a") + e*p.diff("b") + src*b*p.diff("V")

    xx = q*(a*a-b*b)/2 + V
    zz = q*(b*b-a*a)/2 + V
    xz = q*a*b
    residual = q*(c+e)+dq*a+src
    equal(dx(xx)+dz(xz), a*residual-dq*(a*a+b*b)/2-W, "stress x")
    equal(dx(xz)+dz(zz), b*residual, "stress z")
    # Components in the normal and tangent frame, for the jump of T[h].
    g, n, tau = variables("g n tau")
    equal((xx.subst(a=a+g)-xx)*n + (xz.subst(a=a+g)-xz)*tau,
          q*g*(n*a+tau*b)+q*g*g*n/2, "interface traction")
    # Radial multiplier eigenvalues after multiplication by 2*x*r.
    x = Poly("x")
    equal(-(1-x*x)+(1+x*x), 2*x*x, "radial coefficient")
    equal((1-x*x)+(1+x*x), 2, "angular coefficient")
    # Light-cylinder moment, x*d/dx(q*d/dx(x^2)).
    equal(x*(2*(1-x*x)).diff("x"), -4*x*x, "strip moment")
    print("PASS  stress divergence, interface traction, radial and strip identities")
    return xx


def check_flux(normal_stress, arc=F(1), cylinder=F(2), wall=F(1, 2)):
    # Rotate the normal/tangent frame to e_r, e_theta. Multiply the arc
    # integrand by s, so s*R*q/R^2 = h^2-s^2 with h=1/R, u=R*psi_r,
    # v=psi_theta. At infinity u,h -> 0, v -> F' and A -> -s*F'.
    h, s, u, v, A = variables("h s u v A")
    scaled = normal_stress.subst(q=h*h-s*s, a=u, b=v, V=A*A/2)
    equal(scaled, ((h*h-s*s)*(u*u-v*v)+A*A)/2, "scaled outer arc")
    # Both signs of the gradient term are bounded on 0 <= h <= s.
    grad = scaled.subst(A=0)
    bound = s*s*(u*u+v*v)/2
    equal(bound+grad, (h*h*u*u+(2*s*s-h*h)*v*v)/2, "arc lower bound")
    equal(bound-grad, (h*h*v*v+(2*s*s-h*h)*u*u)/2, "arc upper bound")
    nonnegative(2-Poly("t")**2, "arc coefficient with t=h/s")
    potential = scaled.subst(u=0, v=0)
    C = Poly("C")
    equal(potential.subst(A=C*s*s), C*C*s**4/2, "scaled current at the pole")
    wind = (s*v)**2  # s times the density of k in (3)
    gradient = grad.subst(h=0, u=0)
    current = potential.subst(A=-s*v)
    equal(gradient, wind/2, "wind gradient share")
    equal(current, wind/2, "wind current share")
    equal(scaled.subst(h=0, u=0, A=-s*v), gradient+current, "wind split")
    equal(gradient+current, arc*wind, "total outer flux")

    # I is the integrated A^2/r on x=1. The exterior normal is -e_x.
    # The interior normal is +e_x and the interior multiplier is halved.
    k, I = variables("k I")
    traction = normal_stress.subst(q=0, V=I/2)
    equal(traction, I/2, "full radial wall traction")
    exterior_bulk = arc*k-traction
    equal(2*exterior_bulk, cylinder*k-I, "(2) cylinder bound")
    equal(wall*k-traction/2, exterior_bulk/2, "(13) interior wall allowance")
    return wall


def check_reference():
    t, r = variables("t r")
    # (1-x^2) L r^p, divided by r^(p-2) in five dimensions.
    def power(p):
        return p*(p+3)*(1-t*r*r) - (2*t*p+4)*r*r

    equal(power(-3), (6*t-4)*r*r, "dipole residual")
    equal(4*power(-1)+4*r*power(0), -8+16*(t-1)*r*r-16*r**3,
          "reference barriers")
    nonnegative(4-(6*t-4), "residual upper")
    nonnegative(4+(6*t-4), "residual lower")
    require(2*F(4,3)**3 < 8, "side Robin domination")
    # Coefficient in the radial derivative equation after clearing denominators.
    x = Poly("x")
    equal((1+x*x).diff("x")*(1-x*x)-(1+x*x)*(1-x*x).diff("x"),
          4*x, "radial commutator")
    # At r<=1/8 the local ball has x<=3/16.
    require(2*F(3,16)/(1-F(3,16)**2) < 1, "gradient drift")
    require((32+4*12*F(1,8)**2)/(1-F(3,16)**2) <= 64, "gradient source")
    require(2*248/(1-F(1,24)) < 1000, "interior gradient budget")
    require(2*(1000+3*12)/(1-12*F(1,8)**2) < 10**4, "log derivative")
    require(F(1,16)**2 / (2*F(1,10)**3) > 1 and 2*F(1,16)**2 < F(1,10)**2,
            "wall comparison data")
    print("PASS  five-dimensional barriers, commutator and gradient constants")


def check_multiplier():
    x, z, t, m = variables("x z t m")
    r2 = x*x+z*z
    u, v = 3*x*r2/2, z**3+x*x*z/2
    equal(3*(u*x+v*z)-3*r2*r2, 3*x**4/2, "negative Y log dipole times r^2")
    # Polar small-circle flux. Variables t=s^2 and r=rho.
    # First derive the angular component of Y, then use the exact stresses.
    equal(z*u-x*v, x*z*(r2+x*x)/2, "angular Y component")
    r = Poly("r")
    density = (1-r*r*t)*((4*t-5*t*t)*(1+t*t/2)/2+t*t*(1-t)*(1+t))
    equal(density.subst(t=0), 0, "cap constant")
    leading = density.diff("t").subst(t=0)
    equal(leading, 2, "cap leading coefficient")
    # Integral of sin(theta) up to theta_s is asymptotic to theta_s^2/2.
    cap_share = leading.c[()]/2
    require(cap_share == 1, "(16) one cap in units of P/R^2")
    print("PASS  polar cap angular component and leading flux coefficient")
    # Cartesian differentiation, with f_x/f=-mx/r^2, f_z/f=-mz/r^2.
    # Multiplying by r^4 clears normalization by f*r^2 and t=x^2/r^2.
    ux = r2*u.diff("x")-m*x*u
    uz = r2*u.diff("z")-m*z*u
    vx = r2*v.diff("x")-m*x*v
    vz = r2*v.diff("z")-m*z*v
    a = 11*t/4-m*(3*t-1-t*t/2)/2
    c = F(3,2)-a
    off = 2-m*(F(5,2)-t/2)/2
    potential = F(3,2)+t/4-m*(1+t*t/2)/2

    def hom(p, degree):
        result = Poly(0)
        for mon, value in p.c.items():
            i = mon.count("t")
            require(i <= degree and set(mon) <= {"m", "t"}, "homogenization")
            result += value*x**(2*i)*r2**(degree-i)*m**mon.count("m")
        return result

    equal((ux-vz+3*r2*r2/2)/2, hom(a, 2), "N_xx")
    equal((vz-ux+3*r2*r2/2)/2, hom(c, 2), "N_zz")
    equal((uz+vx)/2, x*z*hom(off, 1), "N_xz")
    equal((ux+vz-3*r2*r2/2)/2, hom(potential, 2), "current coefficient")
    require(all(mon.count("m") <= 1 for p in [a,c,off,potential] for mon in p.c),
            "affine interpolation")
    for end in (0,2):
        nonnegative(potential.subst(m=end)-F(1,4), "current lower bound")

    for correction, hi in [(0,F(1,100)),(2,1)]:
        aa = F(11,4)+correction
        cc = c.subst(m=0)+correction*t
        determinant = aa*cc-4*(1-t)
        if not correction:
            equal(determinant, F(1,8)-57*t/16, "cone determinant")
        else:
            nonnegative(determinant-3, "corrected determinant")
        nonnegative(determinant-(aa+cc)/100, "determinant over trace", hi=hi)
        nonnegative(cc, "positive trace", hi=hi)
    a2, c2 = a.subst(m=2), c.subst(m=2)
    nonnegative(a2-F(3,4), "N2 xx lower")
    nonnegative(c2-F(1,4), "N2 zz lower")
    nonnegative(F(1,16)-t*(1-t)*off.subst(m=2)**2, "N2 off diagonal squared")
    nonnegative(a2*c2-t*(1-t)*off.subst(m=2)**2-(a2+c2)/12,
                "N2 determinant over trace")
    print("PASS  cubic field, dipole sign, all matrix entries and cone certificates")
    return cap_share


def check_cutoffs_and_energy():
    t, a, b, c = variables("t a b c")
    # phi, phi', phi'' are a, b, c respectively.
    angular = 4*t*(1-t)*(2*b+t*c)-2*t*(a+t*b)
    equal(angular, -2*t*a+(8*t-10*t*t)*b+4*t*t*(1-t)*c,
          "angular product rule")
    # t now represents r^2/(R^2+r^2) in this radial calculation.
    rf = -2*t
    rrf = rf*rf-rf+2*t*(1-t)*rf.diff("t")
    equal(rrf, -2*t+8*t*t, "second radial derivative")
    nonnegative(-(rrf+4*rf), "radial sign for f0")
    require(6-4*2 <= 0, "radial sign for inverse square")
    eps = F(1,10**16)
    cap = F(1,10**20)
    # log(100)<5, so both log intervals have length at least 9/eps.
    H = 3*t*t-2*t**3
    for order, bound in [(1,2),(2,6)]:
        p = H.diff("t")
        if order == 2:
            p = p.diff("t")
        nonnegative(bound-p, "cutoff upper derivative")
        nonnegative(bound+p, "cutoff lower derivative")
    require(2*eps/9 + 6*(eps/9)**2 < eps, "logarithmic derivative bounds")
    require(2*10**4*cap**2 < F(1,100)-F(1,200), "core loss")
    require(F(1,24)-10*eps-10**4*cap**2 > F(1,200), "transition loss")
    require(F(1,4)-10*eps > 0, "current transition")
    require(2*(12+1+4+4) <= 100, "angular and radial cutoff terms")
    # Absolute bounds for the first and second scaled radial derivatives of
    # lambda*f0*r^4 after division by f0*r^4.
    first = eps+2+4
    second = eps+10+12+2*(eps*2+eps*4+2*4)
    require(2*10**4*(second+first) <= 10**7, "radial correction cost")
    hardy = 10 + 16*4 + 64*10
    require(hardy <= 1000, "weighted Hardy and angular estimate")
    require(F(1,200)-(100*eps+10**8*cap**2)*1000/2 >= F(1,1000),
            "absorbed energy")
    require(F(1,1000)*F(1,2)*F(1,2) >= F(1,10**4), "annulus coefficient")
    require(F(1,10**4)/(4*16*2*8**2) >= F(1,10**9), "projection bound")
    # e < 3, and the cone parameter is at most one.
    floor = F(2,10**110)
    require(F(1,8)*F(1,2)**2*(F(1,32)-F(1,64)) == F(1,2048), "(18) trace")
    require(cap**3 / (2048*3**64) > floor, "wall case")
    require(F(1,10**9) >= floor, "contact case")
    print("PASS  cutoff derivatives, Hardy absorption, wall and projection constants")
    return floor


def check_budget(wall, cap_share, floor):
    k, J, B, E, Io, Ih, S = variables("k J B E Io Ih S")
    # S=P/R^2. Sum the two left-minus-right differences after (9), (15).
    open_part = wall*k+Io-J-B
    equal(open_part, k/2+Io-J-B, "(13) open strip")
    comparison = J+Ih-E
    net = (open_part+comparison).subst(Io=cap_share*S, Ih=cap_share*S)
    equal(net, k/2+2*S-B-E, "(17) interface cancellation and both caps")

    # Multiply the available energy by eta^2 and insert R=eta/L.
    eta, L, P = variables("eta L P")
    available = net+B+E
    scaled = available.subst(k=eta**2*k, S=L**2*P)
    equal(scaled, eta**2*k/2+2*L**2*P, "(21) upper bound times eta^2")
    equal(eta*scaled/2, eta**3*k/4+L**2*eta*P, "geometric budget times L^2")
    require(floor/2 == F(1,10**110), "(1) normalization of c")
    nonnegative(1-Poly("t")**2/4, "(1) 1/(4L^2) <= 1 with t=1/L")
    print("PASS  (13), (17), (21) wall k/2, two caps and (1) geometric constant")
    return available.c[("k",)], available.c[("S",)]


def check_luminosity(wall, caps, conversion=F(1,32)):
    # Clear r^2 in the Cauchy inequality for the horizontal trace.
    x, z, a, b = variables("x z a b")
    equal((1+z*z)*(x*x*a*a+b*b)-(x*a+z*b)**2, (x*z*a-b)**2,
          "cylinder trace square")
    # The coefficient integral is <=(1+z^2)/z<=2z for z>=1.
    t = Poly("t")
    nonnegative(1-t**2, "coefficient integral with t=1/z")
    # z>=1. The two path costs are <=1 and <=log(4z)<2+log(z).
    equal((1+z)**2-1-z*z, 2*z, "vertical path denominator squared")
    nonnegative(4-2*(1+t), "2(1+z) <= 4z for t=1/z")
    require((1+1+F(1,2))**2 > 4, "e^2 > 4 by the exponential series")
    threshold = F(1,32)
    length = F(1,8)
    require(3*threshold+length < F(1,4), "half flux on logarithmic interval")
    energy = F(1,2)*F(1,2)**2*length
    require(energy == F(1,64), "(21) lower bound in units of P^4/k")

    # For k<P and eta<=1, (1) implies c<=2*eta*P<=2*P.
    eta, P, k = variables("eta P k")
    equal(2*eta*P-(eta**3*k+eta*P), eta*(P-k)+eta*k*(1-eta**2),
          "geometric bound for k<P")
    nonnegative(1-t*t, "eta^2 <= 1")
    require(threshold/2 == F(1,64), "large branch k >= cP/64")
    # Small branch: k/2 < P^2/64 <= P^3/(32c), 1/eta <= 2P/c.
    require(wall*threshold == F(1,64), "wall in units of P^2")
    require(2*wall*threshold == conversion, "wall in units of P^3/c")
    cap_bound = caps*2**2
    require(cap_bound == 8, "caps in units of L^2 P^3/c^2")
    nonnegative(9-cap_bound-conversion*t, "8+t/32 <= 9 for t=c/L^2")
    small = energy/9
    require(small == F(1,576), "small branch k >= c^2 P/(576 L^2)")
    ratio = F(1,1024)  # kappa = ratio*c^2/L^2
    require(0 < ratio <= small, "small branch implies k >= kappa P")
    nonnegative(threshold/2-ratio*t, "large branch comparison for t=c/L^2")
    nonnegative(1-ratio*t*t, "kappa <= 1 for t=c/L")
    # Write each new difference as a sum of nonnegative terms.
    c, kap, amp, slope = variables("c kap amp slope")
    equal(2*k-kap*c, kap*(P+k-c)+(k-kap*P)+(1-kap)*k,
          "uniform luminosity bound")
    equal(2*P*amp-kap*c, 2*(P*amp-k)+(2*k-kap*c), "current amplitude bound")
    equal((P**2/2).diff("P"), P, "integrating the linear current bound")
    equal(P**2*slope-kap*c, 2*(P**2*slope/2-k)+(2*k-kap*c),
          "current derivative bound")
    print("PASS  (20) trace, (21) lower bound, P^3/(32c), 8+1/32 <= 9, 576 and 1024")


def expect_rejection(label, test):
    try:
        test()
    except ArithmeticError:
        print(f"PASS  negative control rejected ({label})")
        return
    raise RuntimeError(f"negative control accepted ({label})")


def main():
    normal = check_stress()
    wall = check_flux(normal)
    print("PASS  outer gradient k/2 + current k/2 = k, (2) I <= 2k, I/4 <= k/2")
    check_reference()
    cap_share = check_multiplier()
    floor = check_cutoffs_and_energy()
    wall, caps = check_budget(wall, cap_share, floor)
    check_luminosity(wall, caps)
    expect_rejection("outer flux k/2", lambda: check_flux(normal, arc=F(1,2)))
    expect_rejection("I <= k from this balance", lambda: check_flux(normal, cylinder=1))
    expect_rejection("wall budget k/4", lambda: check_flux(normal, wall=F(1,4)))
    expect_rejection("old P^3/(64c) conversion",
                     lambda: check_luminosity(wall, caps, conversion=F(1,64)))
    t, a, g = variables("t a g")
    expect_rejection("uncorrected matrix on the full quadrant",
                     lambda: nonnegative(F(1,8)-57*t/16, "wrong cone"))
    expect_rejection("reversed quadratic jump",
                     lambda: equal(((a+g)**2-a*a)/2, a*g-g*g/2, "wrong jump"))
    print("All finite checks passed. The PDE and limiting arguments are analytic.")


if __name__ == "__main__":
    main()
