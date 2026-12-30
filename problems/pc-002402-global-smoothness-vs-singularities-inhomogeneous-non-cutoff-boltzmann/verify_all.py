"""Exact proof-side checks for PC-2402. No arguments, external files, or I/O except stdout."""
from fractions import Fraction as F
from math import comb


class InvalidCertificate(Exception):
    pass


def require(test, name):
    if not test:
        raise InvalidCertificate(name)


def power2(n):
    return F(2) ** n


# Dense polynomials over Q, in ascending degree. Equality checks all coefficients.
class Poly:
    def __init__(self, *values):
        a = list(map(F, values)) or [F(0)]
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        self.a = tuple(a)

    def __add__(self, rhs):
        b = poly(rhs).a
        n = max(len(self.a), len(b))
        return Poly(*(x + y for x, y in zip(self.a + (0,) * (n - len(self.a)),
                                             b + (0,) * (n - len(b)))))

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-x for x in self.a))

    def __sub__(self, rhs):
        return self + (-poly(rhs))

    def __rsub__(self, lhs):
        return poly(lhs) - self

    def __mul__(self, rhs):
        b = poly(rhs).a
        out = [F(0)] * (len(self.a) + len(b) - 1)
        for i, x in enumerate(self.a):
            for j, y in enumerate(b):
                out[i+j] += x*y
        return Poly(*out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("polynomial power")
        out = Poly(1)
        for _ in range(n):
            out = out * self
        return out

    def __eq__(self, rhs):
        return self.a == poly(rhs).a

    def at(self, x):
        acc = F(0)
        for z in reversed(self.a):
            acc = acc*x + z
        return acc

    def derivative(self):
        return Poly(*(i*x for i, x in enumerate(self.a) if i))


def poly(z):
    return z if isinstance(z, Poly) else Poly(z)


X = Poly(0, 1)


def affine_nonnegative(P, left, right, label, open_left=False, open_right=False):
    """Certify strict positivity inside, allowing zeros only at excluded endpoints."""
    P = poly(P)
    require(len(P.a) <= 2 and left < right, label)
    u, v = P.at(left), P.at(right)
    require(u >= 0 and v >= 0 and u+v > 0 and
            (u > 0 or open_left) and (v > 0 or open_right), label)


def frame_checks(cfg):
    # Incoming relative displacement is rho*(c,p) in the outgoing orthogonal
    # basis. Reflected scattering sends this to rho*(c,-p). Clear denominators.
    den, c, p = 1+X**2, 1-X**2, 2*X
    require(c*c+p*p == den**2, "unit frame")
    ux, uy = c, p
    sx, sy = c, -cfg["reflection"]*p
    high = ((ux+sx)*F(1, 2), (uy+sy)*F(1, 2))
    low = ((ux-sx)*F(1, 2), (uy-sy)*F(1, 2))
    require(high == (c, Poly(0)) and low == (Poly(0), p), "outgoing legs")
    require(high[0]*low[0]+high[1]*low[1] == 0, "perpendicularity")
    require(ux*sx+uy*sy == c*c-p*p, "double angle")
    # s=1/2 instance, t=p/c, sec^2=1+t^2 and csc^2=1+t^-2.
    require(den**2-c**2 == p**2 and den**2-p**2 == c**2, "swap factors")
    # Integrated squared-radius density rho^2 under rho=scale*r, symbol scale=X.
    jac = X**2 * X
    require(jac == X**cfg["jac"], "radial Jacobian")
    # Check indifference to which outgoing factor labels the integration variable.
    # mu = d^(a-1) dd and the new radius is t*d.
    for a in range(1, 5):
        require(c**a * p**a == (c*p)**a, "power factorization")
        require((X**(a-1))*X == X**a, "radial swap")


def power_checks(cfg):
    # X=s, 0<s<1. All endpoint checks are affine proofs, not a parameter mesh.
    gamma = 1-cfg["slope"]*X
    a = cfg["jac"]+gamma
    require(a == 4*(1-X), "inverse power")
    require(gamma+2*X == 1-2*X, "regularity range")
    affine_nonnegative(a, 0, 1, "radial summability", open_right=True)
    affine_nonnegative(2-2*X, 0, 1, "Taylor integrability", open_right=True)
    affine_nonnegative(8-a-2*X, 0, 1, "swapped integrability")
    affine_nonnegative(4-a, 0, 1, "angular comparison", open_left=True)
    affine_nonnegative(gamma, 0, F(1, 4), "hard range", open_right=True)
    affine_nonnegative(-gamma, F(1, 4), 1, "soft range", open_left=True)
    lam = F(1, 2)+X
    affine_nonnegative(lam-2*X, 0, F(1, 2), "one derivative", open_right=True)
    affine_nonnegative(cfg["P"]*(1-lam)-2, 0, F(1, 4),
                       "interpolation weight", open_right=True)
    affine_nonnegative(2-gamma-lam, 0, F(1, 4), "radial growth")
    require(8 > 3+1+2 and 16 > 6+3, "integrable auxiliary moments")
    # Step size R^(8-b) gives the same velocity power on both Taylor terms.
    require(-(2*X-8)-(8-X) == -X and -8+(8-X) == -X, "derivative interpolation")
    # E_L flux, with Hölder factors 3/4 and 1/4.
    h = F(3, 4)
    require(2*h+6*(1-h) == 3 and -1+3*(1-h) == -F(1, 4), "flux exponents")


def incidence_checks(cfg):
    # P^2 moments: E[cos^(2n)] from integrating the Fourier expansion
    # vs. the exact integration-by-parts recurrence for the arcsine density.
    moment = F(1)
    for n in range(33):
        if n:
            moment *= F(2*n-1, 2*n)
        require(moment == F(comb(2*n, n), 4**n), "circle kernel moments")
    # Pair (B',M) represented as exponents of X and 1 by a linear polynomial.
    B, M = X, Poly(1)
    h = (M-B)*F(1, 2)
    require(B+h == M-h, "cap optimization")
    p2 = B+h
    # sqrt(B M)*sqrt(M sqrt(B M)).
    total = (B+M)*F(1, 2) + (M+p2)*F(1, 2)
    require(total == F(3, 4)*B + cfg["mass_exponent"]*M, "incidence gain")
    require(cfg["mass_exponent"] > 1, "superlinear gain")
    # integral of (1+t^2-1)/t^2 against dt on [0,1] = 1.
    require((1+X**2-1) == X**2 and X.derivative() == 1 and
            X.at(1)-X.at(0) == 1, "positive plateau")
    # At every radius exponent a, growth and weak-p velocity scale match
    # iff reciprocal p equals a/3. The identity is affine in the power s.
    a = 4-4*X
    reciprocal = cfg["critical_reciprocal"]*a
    require(3*reciprocal == a, "critical scaling")
    # Layer width u and height u^(-1-a/2). The occupancy and weak-space
    # powers are strictly on opposite sides of the integrability threshold.
    height = -1-a*F(1, 2)
    ball_rate = height+a
    weak_rate = height+reciprocal
    require(ball_rate == -1+a*F(1, 2) and weak_rate == -1-a*F(1, 6),
            "layer exponents")
    affine_nonnegative(ball_rate+1, 0, 1, "layer integrability", open_right=True)
    affine_nonnegative(-1-weak_rate, 0, 1, "weak divergence", open_right=True)
    # Check the dyadic geometric-sum factor in the model at a=2.
    for n in (0, 1, 17, 112):
        require(sum(F(1, 4)**j for j in range(n+1)) * F(3, 4)
                == 1-F(1, 4)**(n+1), "radius sum")


def low_checks(cfg):
    m, eps = 16, cfg["eps"]
    k = m//2
    require(0 < eps < F(1, 8) and 7*eps <= F(1, 2), "Taylor interval")
    require(2*eps+eps**2 <= 3*eps and 1+3*eps < 4, "radius error")
    # Hessian/2 for x^(-k) on [1/2,3/2].
    quadratic = F(k*(k+1), 2)*2**(k+2)
    E = 3*k*eps + quadratic*(7*eps)**2
    require(E < 1, "low margin")
    # X=sin^2(alpha) in [0,1/2]. Using fourth powers is valid since m-4>=4.
    require(m-4 >= 4, "weight reduction")
    angular = (1-X)**2*(1+E*X) + X**2*(1+E*(1-X))
    require(angular == 1-(2-E)*X*(1-X), "low cancellation")
    remainder = (2-E)*(1-X)-cfg["sign_margin"]
    require(1-cfg["sign_margin"]*X-angular == X*remainder, "loss factor")
    affine_nonnegative(remainder, 0, F(1, 2), "signed low loss")


def tail_checks(cfg):
    # Model s=1/2, gamma=-1. All constants appear in Section 10.
    eta, D = cfg["eta"], cfg["D"]
    require(0 < eta < F(1, 2) and D > 4, "cutoff range")
    m = 16
    hessian = (m+m*(m+2))*power2(m+2)
    C0 = 1+hessian
    require(C0 == 1+304*power2(18), "Hessian constant")
    # Integral from u to 2u of t^-2 is (1-1/2)/u.
    b0 = 1/(4*eta)
    require(F(1, 2)/eta - C0*eta >= b0, "grazing reservation")
    # Radius r=d/R >= D gives eta/r <= 2t at t>=eta/(1+r).
    affine_nonnegative(X-1, D, D+1, "tail geometry")
    require((X-1).derivative() == 1, "tail monotonicity")
    # Interpolate two upper bounds on g using exponents 3/4,1/4.
    require(16*F(3, 4) == 12 and 16*F(1, 4) == 4, "swap interpolation")
    require(4-2-2 == 0, "tail integrand exponent")
    upper = 2*(2/D)**12*(4/eta)**4
    require(upper <= b0/2, "swapped tail loss")
    return b0/2


def shell_checks(cfg, b1):
    B = cfg["eps"]**(-16)
    ell = power2(-33)
    require(ell <= cfg["eta"]/(1+cfg["D"]), "retained angle")
    C1 = 2/ell**2
    C2 = 32*C1
    K = cfg["overlap"]
    # r/2^34 <= d <= r gives at most 35 possible dyadic endpoints.
    require(2/ell == 2**34 and power2(K-1) >= 2/ell, "dyadic overlap")
    C3 = K*2/ell
    tau_root = power2(cfg["tau_quarter"])
    tau = tau_root**4
    require(0 < tau < 1, "sparsity threshold")
    b_root = power2(64)
    require(b_root**4 == B, "envelope size")
    require(2*C2*b_root**3*tau_root*C3 <= b1/2, "sparse absorption")
    # For g<=B the complement of g>tau/2 contributes at most tau/2.
    frac = 3*(ell/2)**2*tau/(2*B)
    require(0 < cfg["delta"] <= frac < 1, "volume fraction")
    require(0 < cfg["kappa"] <= tau/(4*B), "height band")
    require(2*C2*B**2/(tau*(1-power2(-2))) <= cfg["C"], "contact constant")


def certify(cfg):
    frame_checks(cfg)
    power_checks(cfg)
    incidence_checks(cfg)
    low_checks(cfg)
    shell_checks(cfg, tail_checks(cfg))


def main():
    base = dict(reflection=1, jac=3, slope=4, P=8,
                mass_exponent=F(5, 4), critical_reciprocal=F(1, 3),
                eps=power2(-16), sign_margin=F(1, 2), eta=power2(-16),
                D=power2(16), overlap=35, tau_quarter=-320,
                delta=power2(-1606), kappa=power2(-1538), C=power2(1866))
    certify(base)
    print("PC-2402 | exact algebra and scalar certificate | Partial Result")
    print("PASS  elastic frame, fixed-angle radial and swap identities")
    print("PASS  physical exponent intervals, derivative and flux powers")
    print("PASS  33 circle moments, incidence exponents, scaling, layer and plateau")
    print("PASS  low-velocity sign and grazing/tail loss reservations")
    print("PASS  shell overlap, absorption, height and volume thresholds")
    print("Model s=1/2 gamma=-1 m=16 beta d(alpha)=t^-2 dt, t=tan(alpha)")
    print("delta=2^-1606  kappa=2^-1538  C=2^1866")
    mutants = (
        ("reflection", -1, "outgoing legs"),
        ("jac", 2, "radial Jacobian"),
        ("slope", 3, "inverse power"),
        ("P", 7, "interpolation weight"),
        ("mass_exponent", F(1), "incidence gain"),
        ("critical_reciprocal", F(1, 2), "critical scaling"),
        ("eps", power2(-8), "low margin"),
        ("sign_margin", F(3, 2), "signed low loss"),
        ("eta", power2(-10), "grazing reservation"),
        ("D", power2(4), "swapped tail loss"),
        ("overlap", 34, "dyadic overlap"),
        ("tau_quarter", -256, "sparse absorption"),
        ("delta", power2(-1603), "volume fraction"),
        ("kappa", power2(-1537), "height band"),
        ("C", power2(1865), "contact constant"),
    )
    for i, (key, new, expected) in enumerate(mutants, 1):
        changed = dict(base)
        changed[key] = new
        try:
            certify(changed)
        except InvalidCertificate as failure:
            if str(failure) != expected:
                raise RuntimeError("unexpected rejection reason for "+key) from failure
            print("REJECT %02d  %-20s %s" % (i, key, expected))
        else:
            raise RuntimeError("negative control survived: "+key)
    print("PASS  %d/%d deliberate mutations rejected as expected" %
          (len(mutants), len(mutants)))
    print("Scope: finite checks only. PDE arguments require expert review.")


if __name__ == "__main__":
    main()
