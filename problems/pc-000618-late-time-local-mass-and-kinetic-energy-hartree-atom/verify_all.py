"""Exact finite checks for PC-618. No PDE simulation or external input."""

from fractions import Fraction as Q
from math import factorial


class Failure(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Failure(label)


class Poly:
    """Sparse rational polynomials. A monomial is a sorted tuple of names."""

    def __init__(self, terms):
        self.terms = {key: Q(v) for key, v in terms.items() if v}

    @staticmethod
    def lift(x):
        return x if isinstance(x, Poly) else Poly({(): Q(x)})

    def __add__(self, rhs):
        data = self.terms.copy()
        for k, v in self.lift(rhs).terms.items():
            data[k] = data.get(k, 0) + v
        return Poly(data)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __sub__(self, rhs):
        return self + (-rhs)

    def __rsub__(self, lhs):
        return -self + lhs

    def __mul__(self, rhs):
        data = {}
        for a, u in self.terms.items():
            for b, v in self.lift(rhs).terms.items():
                k = tuple(sorted(a + b))
                data[k] = data.get(k, 0) + u * v
        return Poly(data)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("only nonnegative integer powers")
        result = self.lift(1)
        for _ in range(n):
            result = result * self
        return result

    def deriv(self, field):
        """Derivation specified on the generators, extended by Leibniz."""
        ans = self.lift(0)
        for monomial, coeff in self.terms.items():
            for i, name in enumerate(monomial):
                if name in field:
                    rest = monomial[:i] + monomial[i + 1:]
                    ans += Poly({rest: coeff}) * field[name]
        return ans


def variables(names):
    return tuple(Poly({(name,): 1}) for name in names.split())


def identity(lhs, rhs, label):
    require(not (Poly.lift(lhs) - rhs).terms, label)


def nonnegative_coeffs(p, label):
    require(p.terms and min(p.terms.values()) >= 0, label)


BASE = dict(
    direct=Q(1, 2), field=2, radial=4, fourth=4, attraction=2,
    cross=-4, epsilon=Q(1, 12), clock=Q(3, 2), horizon=Q(9, 4),
    comparison=Q(3, 2), square=Q(1, 6), loggamma=2, speed=1,
    phase=Q(1, 2), crossing=Q(1, 2), cap=3,
)


def trial(c):
    # Unit n and a. The conserved pair term counts both orders of radii.
    integral = lambda n, b: Q(factorial(n), b ** (n + 1))
    require(4 * integral(2, 2) == 1 and 4 * integral(1, 2) == 1,
            "trial normalization")
    r, = variables("r")
    outer = 2 * r + 1
    identity(outer.deriv({"r": 1}) - 2 * outer, -4 * r,
             "ordered Coulomb primitive")
    pair = 8 * (2 * integral(3, 4) + integral(2, 4))
    require(pair == Q(5, 8), "ordered Coulomb integral")
    n, a, z = variables("n a z")
    energy = n * a**2 - z * n * a + c["direct"] * pair * a * n**2
    # Simultaneous substitution using multiplication of monomials.
    def at_test(p):
        val = {"n": Q(16, 15) * z, "a": Q(1, 3) * z, "z": z}
        out = Poly.lift(0)
        for key, coef in p.terms.items():
            term = Poly.lift(coef)
            for k in key:
                term *= val[k]
            out += term
        return out
    identity(at_test(energy), -Q(16, 135) * z**3, "trial energy")
    for name in ("n", "a"):
        identity(at_test(energy.deriv({name: 1})), 0, "trial criticality")
    t, w, k, s = variables("T W K s")
    identity(4*t*(s**2*t-s*w+k), (2*s*t-w)**2+4*t*k-w**2,
             "dilation discriminant")
    identity(4*t-2*w, 2*(t+(t-w)), "localized kinetic identity")


def stress(c):
    # r is the radius, b the inverse radius, q = g', u = g'', v = g'''.
    r, b, g, q, u, v, x, y = variables("r b g q u v X Y")
    dr = {"r": 1, "b": -b**2, "g": q, "q": u, "u": v}
    trace = q + 2*g*b
    radial_laplacian = trace.deriv(dr).deriv(dr) + 2*b*trace.deriv(dr)
    identity(radial_laplacian, v+c["fourth"]*b*u, "radial bilaplacian")
    stress_form = trace*(x**2+y**2)-c["field"]*(q*x**2+g*b*y**2)
    identity(stress_form, (2*g*b-q)*x**2+q*y**2, "stress tensor")
    identity((2*g*b-q)*b**2, -(g*b**2).deriv(dr), "flux measure")
    gap, = variables("gap")
    # g/r^2 = zeta + gap, g' = 2r*zeta
    zeta, = variables("zeta")
    nonnegative_coeffs(2*r*(zeta+gap)-2*r*zeta, "flux positivity")
    m, z = variables("m Z")
    identity(m**2-c["attraction"]*z*m, (m-z)**2-z**2, "mass root")
    # eta r^3 |v' + v/r|^2 after integrating the rho' cross term.
    eta, de, rho, drho, kin = variables("eta de rho drho kin")
    dr.update({"eta": de, "rho": drho})
    expanded = eta*(r**3*kin+r**2*drho+r*rho)
    integrated = expanded-(eta*r**2*rho).deriv(dr)
    identity(integrated, r**3*eta*kin-(r*eta+r**2*de)*rho,
             "weighted Hardy identity")
    identity(2*c["radial"]*(r**3*kin-r*rho),
             8*r**3*kin-2*c["fourth"]*r*rho, "cubic Hardy cancellation")


def barrier(c):
    # v=A+iB, partial_r v=X+iY, j=A*Y-B*X.
    a, b, x, y, u = variables("A B X Y speed")
    rho, j, t = a**2+b**2, a*y-b*x, x**2+y**2
    identity(c["radial"]*t+c["cross"]*u*j+u**2*rho,
             (2*x+u*b)**2+(2*y-u*a)**2, "moving ramp square")
    identity(4*t-2*u*j+Q(1, 4)*u**2*rho,
             (2*x+Q(1, 2)*u*b)**2+(2*y-Q(1, 2)*u*a)**2,
             "exterior step square")
    # Inner mass >= 3Z/2, valid for m > 2Z after a small tail loss.
    e = c["epsilon"]
    require(0 < e < 1 and Q(3, 2)*(1-e) > (1+e)**3,
            "inner ball force margin")
    z, surplus = variables("Z surplus")
    nonnegative_coeffs(2*(Q(3, 2)*z+surplus)*(1-e)
                       - c["attraction"]*z*(1+e)**3, "pair ordering")
    nonnegative_coeffs((2*z+surplus)**2-2*z*(2*z+surplus),
                       "strict mass forcing")


def scales(c):
    clock, horizon, comparison = c["clock"], c["horizon"], c["comparison"]
    # Each value below is an exponent of R. Error terms normalized by R.
    require(clock-1 == Q(1, 2) and clock-2 == -Q(1, 2),
            "exterior current clock")
    require(clock < horizon and 1 < comparison <= Q(2, 3)*horizon,
            "ramp ordering")
    terms = [clock-comparison/2-1, clock+horizon-3-1]
    require(max(terms) == -Q(1, 4) and min(terms) == -Q(1, 4),
            "interpolation errors")
    require(clock-Q(1, 2)-1 == 0, "distant ramp scaling")
    require(2*clock-3 == 0 and clock-3+2-Q(1, 2) == 0,
            "cubic moment scales")
    a, h, time = variables("alpha H t")
    # Convex interpolation with F'' >= -a, after clearing 2H.
    end, = variables("end")
    identity(time*(2*end+a*h**2)-a*time**2*h,
             2*time*end+a*time*h*(h-time), "convex interpolation")
    # At the intersection both radii to the 3/2 power agree.
    start, Lpow = variables("start Lpow")
    crossing = c["crossing"]*start+(Lpow-1)*Q(1, 3)
    identity(1+Q(3, 2)*crossing, Lpow+Q(3, 2)*(start-crossing),
             "current comparison crossing")
    # Radius in units of R. Bad part of ramp subtraction is supported
    # after D*R. In each branch evaluate the guaranteed margin over R.
    extra, slack, offset, excess = variables("extra slack offset excess")
    D0 = 2+extra
    C0 = 2*D0+c["cap"]
    D = C0+1+slack
    # a/R <= 2D0 because (1+t/R^(3/2))^2 <= 4 < 2^3.
    # For r/R = C0 + offset below D, the reference ramp is zero.
    nonnegative_coeffs(C0+offset-2*D0-1-1, "near ramp margin")
    # For r/R = D + excess the reference ramp is at most excess.
    nonnegative_coeffs(D+excess-2*D0-1-excess-1, "far ramp margin")


def cubic(c):
    # Input X+iY now denotes the Hardy-corrected derivative.
    x, y, a, b, r, gamma = variables("X Y A B r gamma")
    j, rho = a*y-b*x, a**2+b**2
    shift = c["square"]*gamma*r
    retained = 3*2*c["radial"]*r
    residual = retained*(x**2+y**2-(x+shift*b)**2-(y-shift*a)**2)
    identity(residual, Q(4, 3)*gamma*(6*r**2*j)
             -Q(2, 3)*gamma**2*r**3*rho, "cubic current square")
    # d/d(log s) is the Euler operator s d/ds.
    s, y0, y1, y2 = variables("s y y1 y2")
    field = {"s": s, "y": y1, "y1": y2}
    J = s**2*y0
    EJ = J.deriv(field)
    EEJ = EJ.deriv(field)
    k = c["loggamma"]
    lhs = EEJ-EJ-Q(4, 3)*k*EJ+Q(2, 3)*k**2*J
    identity(lhs, s**2*(y2+Q(1, 3)*y1-Q(2, 3)*y0), "logarithmic ODE")
    require(2-Q(8, 3)*k+Q(2, 3)*k**2 < 0, "logarithmic sign")
    require(1-2 < 1-1 < 1, "test function powers")


def propagation(c):
    # Positive frequency delta, on x/L <= 2. Test weakest velocity.
    d, gap = variables("delta gap")
    require(c["speed"] > 0, "expanding cone")
    nonnegative_coeffs(2*d-c["speed"]*d*(2-gap), "cone velocity margin")
    # In frequency convolution xi < delta <= eta.
    a, b = variables("delta_minus_xi eta_minus_delta")
    nonnegative_coeffs((a+b)-a, "leakage frequency majorant")
    # || |xi|^(1/2) L ahat(L xi) ||_1^2 and external factor 1/L.
    require(2*(1-1-Q(1, 2))-1 == -2, "leakage scaling")
    for j in (0, 1):
        by_parts = 5
        require(1+j-by_parts < 0 and 1-by_parts <= -2,
                "dyadic kernel tails")
    require(1+(-1) > -1, "first kernel moment at zero")
    # Oscillatory integral over P >= 1 for z < -1, two integrations.
    require(1-2 < 0 and -2*2 < -1, "restricted free kernel summability")
    require(2*2-1-1 == 2, "free smoothing radial power")
    # Chord length w = sqrt(2 - 2 cos(theta)) on the unit sphere.
    # The inverse chord in the spherical average cancels the Jacobian.
    chord, = variables("w")
    identity(-(1-Q(1, 2)*chord**2).deriv({"w": 1}), chord,
             "angular integral Jacobian")


def variance(c):
    # b=1/t, phase coefficient p in gradient - i p x/t.
    b, I, Ip, T, W = variables("b I Ip T W")
    p = c["phase"]
    E = T-W
    S = T-Q(1, 2)*p*b*Ip+p**2*b**2*I
    B = S-W
    dt = {"I": Ip, "Ip": 8*T-4*W, "b": -b**2}
    # E constant, so only differentiate B-E.
    identity(b*B+(B-E).deriv(dt), -b*S, "variance derivative")
    t, k = variables("root_T root_K")
    identity(t**2-2*k*t, t*(t-2*k), "kinetic root")
    require(Q(16, 135) < 4*Q(16, 135), "small mass comparison")


CHECKS = [
    ("trial integrals, variational constants", trial),
    ("radial virial, field stress, flux and Hardy", stress),
    ("moving squares and inner ball force", barrier),
    ("ramp interpolation and rescaling", scales),
    ("retained current and logarithmic ODE", cubic),
    ("radial propagation and smoothing powers", propagation),
    ("variance, kinetic root and mass range", variance),
]

MUTATIONS = [
    ("direct", 1, "trial energy"),
    ("field", 1, "stress tensor"),
    ("fourth", 3, "radial bilaplacian"),
    ("attraction", 1, "mass root"),
    ("radial", 3, "cubic Hardy cancellation"),
    ("cross", 4, "moving ramp square"),
    ("epsilon", Q(1, 4), "inner ball force margin"),
    ("horizon", Q(5, 2), "interpolation errors"),
    ("comparison", Q(7, 4), "ramp ordering"),
    ("crossing", Q(1, 3), "current comparison crossing"),
    ("cap", 1, "near ramp margin"),
    ("square", Q(1, 3), "cubic current square"),
    ("loggamma", 1, "logarithmic ODE"),
    ("speed", Q(3, 2), "cone velocity margin"),
    ("phase", 1, "variance derivative"),
]


def main():
    print("PC-618 | Partial Result | exact rational and polynomial checks")
    for name, check in CHECKS:
        check(BASE)
        print("PASS", name)
    print("Force ratio at epsilon=1/12 and inner mass=3Z/2:",
          Q(3, 2)*(1-BASE["epsilon"])/(1+BASE["epsilon"])**3)
    for key, value, expected in MUTATIONS:
        case = dict(BASE)
        case[key] = value
        try:
            for _, check in CHECKS:
                check(case)
        except Failure as error:
            require(str(error) == expected, "wrong rejection for " + key)
            print("REJECT", key + "=" + str(value), "|", str(error))
        else:
            raise Failure("undetected mutation " + key)
    print("PASS", len(CHECKS), "groups and", len(MUTATIONS), "negative controls")
    print("Scope: finite identities and inequalities only. PDE arguments in proof.md.")


if __name__ == "__main__":
    main()
