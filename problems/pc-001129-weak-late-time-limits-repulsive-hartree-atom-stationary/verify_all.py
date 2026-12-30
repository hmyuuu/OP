"""Finite exact checks for PC-1129. No I/O except stdout. No PDE solver."""
from fractions import Fraction as F


class Failed(Exception):
    pass


# A polynomial is a sparse map sorted monomial (tuple of names) -> rational.
class Poly(dict):
    def __init__(self, arg=0):
        if isinstance(arg, str):
            arg = {(arg,): F(1)}
        elif isinstance(arg, (int, F)):
            arg = {(): F(arg)}
        super().__init__((m, F(v)) for m, v in arg.items() if v)

    def __add__(self, other):
        out = dict(self)
        for m, v in Poly(other).items():
            out[m] = out.get(m, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        out = {}
        rhs = Poly(other)
        for a, u in self.items():
            for b, v in rhs.items():
                m = tuple(sorted(a + b))
                out[m] = out.get(m, 0) + u * v
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("only polynomial powers")
        out = Poly(1)
        for _ in range(n):
            out = out * self
        return out

    def diff(self, field):
        # Apply a derivation given by the images of the generators.
        out = Poly()
        for m, v in self.items():
            for i, name in enumerate(m):
                if name in field:
                    out += Poly({m[:i] + m[i+1:]: v}) * field[name]
        return out


def symbols(names):
    return tuple(Poly(x) for x in names.split())


def equal(tag, left, right=0):
    if Poly(left) - Poly(right):
        raise Failed(tag)


def nonnegative(tag, expression):
    # All indeterminates in each call denote nonnegative reals.
    if any(c < 0 for c in Poly(expression).values()):
        raise Failed(tag)


def check_field(bug):
    z, zbar, P, c = symbols("z zbar P c")
    # c represents 4*pi. Sum all three independent second-order jets.
    field_product = P*z
    lap_f = lap_z = grad_f_z = grad_z_z = Poly()
    pxx, pyy = symbols("pxx pyy")
    pzz = -c*z*zbar - pxx - pyy
    for i, pii in enumerate((pxx, pyy, pzz)):
        zi, zii, pi = symbols("zi%d zii%d pi%d" % (i, i, i))
        D = {"z": zi, "P": pi, "zi%d" % i: zii, "pi%d" % i: pii}
        lap_f += field_product.diff(D).diff(D)
        lap_z += zii
        grad_f_z += field_product.diff(D)*zi
        grad_z_z += zi**2
    k = 1 if bug == "omit one mixed derivative" else 2
    lhs = z**2*lap_f - z*field_product*lap_z - k*z*grad_f_z + 2*field_product*grad_z_z
    equal("field identity (4)", lhs, -c*z**4*zbar)

    # Sums of endpoints, with the reflection of the conjugate spectrum.
    a, width = symbols("alpha width")
    b = a + width
    conj_top = -b if bug == "reflect wrong endpoint" else -a
    equal("upper support gap", sum([b]*4) + conj_top - sum([b]*3), width)
    equal("lower support gap", 3*a - (4*a-b), width)


def check_radial(bug):
    a, ax, axx, axxx, b, bx, bxx, bxxx, U, Ux = symbols(
        "a ax axx axxx b bx bxx bxxx U Ux")
    D = dict(a=ax, ax=axx, axx=axxx, b=bx, bx=bxx, bxx=bxxx, U=Ux)
    at = -bxx + U*b
    bt = axx - U*a
    T = dict(a=at, ax=at.diff(D), b=bt, bx=bt.diff(D))
    rho, J, K = a*a + b*b, a*bx - b*ax, ax*ax + bx*bx
    dr, dJ = rho.diff(D), J.diff(D)
    ddr = dr.diff(D)
    dddr = ddr.diff(D)
    equal("continuity", rho.diff(T), -2*dJ)
    equal("kinetic determinant (13)", rho*K, F(1,4)*dr**2 + J**2)
    force = 1 if bug == "reverse electric force" else -1
    equal("momentum (12)", J.diff(T), F(1,2)*dddr - 2*K.diff(D) + force*rho*Ux)
    k = 2 if bug == "halve flux product" else 4
    rhs = (F(1,2)*rho**2*dddr - rho*dr*ddr - k*rho*J*dJ
           + F(1,2)*dr**3 + 2*dr*J**2 - rho**3*Ux)
    equal("node-safe identity (14)", rho**2 * J.diff(T), rhs)

    # Independent formal support grading of (14) with Ux = (Z-M)/r^2.
    # The integer in each tuple grades factors by their upper bounds C or B.
    C, slack = symbols("C slack")
    B = C + slack
    grades = [(2, 1), (3, 0), (3, 0), (1, 2), (3, 0), (1, 2), (3, 0)]
    Dmax = C + 2*B
    for i, (nr, nm) in enumerate(grades):
        nonnegative("radial degree %d" % i, Dmax - (nr*C + nm*B))
    # 4C <= C + 2B implies factor * B >= C.
    factor = F(1, 2) if bug == "overstate contraction" else F(2, 3)
    equal("radial contraction", factor*B-C, F(1,3)*(Dmax-4*C))
    if not 0 < factor < 1:
        raise Failed("contraction range")


def check_strip(bug):
    # Real and imaginary parts on the Fourier side for the wave.
    t, y, q, omega = symbols("tau eta q omega")
    # q is |xi'|^2. Apply the conjugated derivative twice to a plane wave.
    def cmul(z, w):
        a, b = z
        c, d = w
        return (a*c - b*d, a*d + b*c)

    real, imag = cmul((t, y), (t, y))
    mod_squared = (omega - q + real)**2 + imag**2
    s = omega - y*y - q + t*t
    equal("normal derivative budget (7)", mod_squared - 4*t*t*y*y, s*s)
    # Numerator of (r-iA)^-1, checked against the original denominator.
    r, A = symbols("r A")
    numerator = (r, -A if bug == "use wrong resolvent branch" else A)
    denom = r*r + A*A
    product = cmul(numerator, (r, -A))
    equal("resolvent branch", product[1])
    equal("resolvent normalization", product[0], denom)
    norm2, unused = cmul(numerator, (numerator[0], -numerator[1]))
    equal("resolvent imaginary part", numerator[1]*denom, A*norm2)
    equal("real squared modulus", unused)
    # Low frequencies: 0 <= q <= 4 t^2. Show endpoint and slack.
    d = Poly("d")
    low = 4*t*t-d
    nonnegative("low frequency", 5*t*t - (t*t+low))
    # High frequencies: q = 4 t^2 + d.
    high = 4*t*t + d
    ratio = F(2,3) if bug == "increase elliptic constant" else F(3,5)
    nonnegative("high frequency (9)", y*y + high - t*t - ratio*(t*t+high))
    # B^-1 source gain, field inverse cost, multiplier gain.
    equal("coupling power", F(-1,2)+1+F(-1,2), 0)
    equal("field error power", -1+1+F(-1,2), F(-1,2))
    # d = 2d' + gap, T = exp(tau*d). Both exponents must be negative.
    inner, gap = symbols("inner gap")
    outer = 2*inner + gap
    logT = (2 if bug == "double cutoff exponent" else 1)*outer
    for name, exponent in (("space", inner - outer + F(1,2)*logT),
                           ("time", inner - F(1,2)*logT)):
        equal(name + " cutoff", exponent, -F(1,2)*gap)
    # Polar elliptic conjugation with L = angular momentum.
    sigma, L, xi = symbols("sigma ell ixi")
    u = xi + sigma
    equal("polar factorization", u**2 + u - L*(L+1), (u-L)*(u+L+1))


def check_virial(bug):
    # All radial Laplacians in this check carry a common factor r^2.
    # In three dimensions r^2 Delta = D^2 + D with D = r*d/dr.
    a, h, k, m = symbols("a h k m")
    D = dict(a=h, h=k, k=m)

    def lap(p):
        return p.diff(D).diff(D) + p.diff(D)

    # Multiply the remainder in (16) by 2h r^2.  First the a*phi
    # test and divergence term, then the weighted radial Hardy bound.
    virial = 2*h*lap(a) - h*lap(3*a+h)
    hardy = (0 if bug == "drop Hardy term" else h*h) + 2*h*lap(h) - k*k
    equal("Hardy cancellation (17)", virial + hardy, h*m - k*k)

    # t=(r/L)^p, y=r^p. Represent a rational function by numerator
    # over (1+t)^n. D p = 0, D t = p*t, D y = p*y.
    p, t, y = symbols("p t y")
    field = dict(t=p*t, y=p*y)
    def num_derivative(num, n):
        return num.diff(field)*(1+t) - n*p*t*num

    H = num_derivative(y, 1)
    K = num_derivative(H, 2)
    M = num_derivative(K, 3)
    equal("truncated h", H, p*y)
    # h*D^2h-(Dh)^2 has denominator (1+t)^6. Divide by 2h r^2.
    sign = 1 if bug == "reverse truncation sign" else -1
    equal("truncated remainder (17)", H*M - K*K, sign*2*H*p**3*y*t)
    nonnegative("moment domination", (1+t)**4-t)
    # With z=Z/r, testing with a*phi supplies 2a(mu+z-V).
    mu, z, V = symbols("mu z V")
    equal("nuclear balance", 2*a*(mu+z-V)-a*z, a*(2*mu+z-2*V))


groups = (
    ("Coulomb elimination and wave spectrum", check_field),
    ("radial flux, stress and mass spectrum", check_radial),
    ("strip estimates and localization", check_strip),
    ("virial, Hardy and truncated moments", check_virial),
)

mutations = (
    (0, "omit one mixed derivative", "field identity (4)"),
    (0, "reflect wrong endpoint", "upper support gap"),
    (1, "reverse electric force", "momentum (12)"),
    (1, "halve flux product", "node-safe identity (14)"),
    (1, "overstate contraction", "radial contraction"),
    (2, "use wrong resolvent branch", "resolvent branch"),
    (2, "increase elliptic constant", "high frequency (9)"),
    (2, "double cutoff exponent", "space cutoff"),
    (3, "drop Hardy term", "Hardy cancellation (17)"),
    (3, "reverse truncation sign", "truncated remainder (17)"),
)


def main():
    print("PC-1129 | Partial Result | exact rational checks")
    for desc, check in groups:
        check(None)
        print("PASS", desc)
    for index, change, target in mutations:
        try:
            groups[index][1](change)
        except Failed as error:
            if str(error) != target:
                raise
            print("REJECT", change, "->", target)
        else:
            raise RuntimeError("undetected mutation " + change)
    print("PASS", len(groups), "groups and", len(mutations), "expected rejections")
    print("Scope: finite algebra only. The analytic proof is in proof.md.")


if __name__ == "__main__":
    main()
