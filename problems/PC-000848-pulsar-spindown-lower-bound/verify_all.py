#!/usr/bin/env python3
"""Exact finite checks for the PC-848 proof. No inputs or external packages."""
import sys
from fractions import Fraction as F
from math import comb

if not __debug__:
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
    equal(density.diff("t").subst(t=0), 2, "cap leading coefficient")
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
    require(cap**3 / (2048*3**64) > F(2,10**110), "wall case")
    require(F(1,10**9) >= F(2,10**110), "contact case")
    print("PASS  cutoff derivatives, Hardy absorption, wall and projection constants")


def check_luminosity():
    # Clear r^2 in the Cauchy inequality for the horizontal trace.
    x, z, a, b = variables("x z a b")
    equal((1+z*z)*(x*x*a*a+b*b)-(x*a+z*b)**2, (x*z*a-b)**2,
          "cylinder trace square")
    # The coefficient integral is <=(1+z^2)/z<=2z for z>=1.
    nonnegative(1-Poly("t")**2, "coefficient integral with t=1/z")
    require(F(3,32)+F(1,8) < F(1,4), "half flux on logarithmic interval")
    require(F(1,2)*F(1,4)*F(1,8) == F(1,64), "logarithmic energy")
    require(F(1,128)*2 == F(1,64), "k/4 conversion using P>=c/2")
    require(8+F(1,64) <= 9, "right side of alternative")
    require(64*9 == 576 and 576 <= 1024, "universal ratio")
    print("PASS  cylinder trace square, magnetic dominance and luminosity budgets")


def expect_rejection(label, test):
    try:
        test()
    except ArithmeticError:
        print(f"PASS  negative control rejected ({label})")
        return
    raise RuntimeError(f"negative control accepted ({label})")


def main():
    check_stress()
    check_reference()
    check_multiplier()
    check_cutoffs_and_energy()
    check_luminosity()
    t, a, g = variables("t a g")
    expect_rejection("uncorrected matrix on the full quadrant",
                     lambda: nonnegative(F(1,8)-57*t/16, "wrong cone"))
    expect_rejection("reversed quadratic jump",
                     lambda: equal(((a+g)**2-a*a)/2, a*g-g*g/2, "wrong jump"))
    print("All finite checks passed. The PDE and limiting arguments are analytic.")


if __name__ == "__main__":
    main()
