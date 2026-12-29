"""Exact checks for PC-004399. Standard library, no data files or network.

Analytic hypotheses (including existence of separated projected sets) belong
to proof.md. The two rational boxes below test the finite construction only.
"""
from fractions import Fraction as Q
from math import comb


class Rejection(Exception):
    """An invalid mathematical certificate or bound."""


def require(ok, reason):
    if not ok:
        raise Rejection(reason)


class Poly:
    """Sparse commutative polynomials over Q. Variables are single letters."""
    def __init__(self, data):
        if isinstance(data, str):
            data = {data: 1}
        if not isinstance(data, dict):
            data = {"": Q(data)}
        self.c = {key: Q(v) for key, v in data.items() if v}

    @staticmethod
    def cast(value):
        return value if isinstance(value, Poly) else Poly(value)

    def __add__(self, rhs):
        out = self.c.copy()
        for k, v in self.cast(rhs).c.items():
            out[k] = out.get(k, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.c.items()})

    def __sub__(self, rhs):
        return self + (-self.cast(rhs))

    def __rsub__(self, lhs):
        return self.cast(lhs) + (-self)

    def __mul__(self, rhs):
        out = {}
        for k, u in self.c.items():
            for j, v in self.cast(rhs).c.items():
                idx = "".join(sorted(k + j))
                out[idx] = out.get(idx, 0) + u * v
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(type(n) is int and n >= 0, "power")
        a = Poly(1)
        for _ in range(n):
            a = a * self
        return a


def identity(a, b, reason):
    require(not (Poly.cast(a) - b).c, reason)


def energy(force_cost=1, cutoff=4):
    # Divide the energy inequality by viscosity. X is the V norm.
    x, f, u = map(Poly, "xfu")
    identity(2*x*x - 2*f*x, x*x - force_cost*f*f + (x-f)**2,
             "Young remainder")
    # u = 1/lambda_1. Both F^2 nu L and R^2 equal f^2 u.
    integrated = f**2*u + f**2*u
    identity(integrated, 2*f*f*u, "energy window")
    require(cutoff > 0, "cutoff")
    bad = Q(2, cutoff*cutoff)
    require(bad <= Q(1, 8), "bad-time budget")
    return 1-bad


def mild(scale=32, exponent=Q(3, 4)):
    # tau^(1/4) = nu^(3/4)/(scale C r), r = M+F.
    # Variables a,b represent nu^(3/4), C r.
    a, b = map(Poly, "ab")
    require(scale > 0 and 0 < exponent < 1, "mild parameters")
    require(Q(1, 2)*Q(1, 2) + Q(1, 2) == exponent, "kernel power")
    # Dimensionless bilinear norm beta = (integrated norm)*r.
    beta = 1 / ((1-exponent)*scale)
    identity((beta * scale * a * b)**4, (4*a*b)**4, "lifespan scaling")
    image = 1 + 4*beta
    lip = 4*beta
    require(image <= Q(3, 2) and lip <= Q(1, 2), "mild ball")
    return beta, image, lip


def tail(overlap=1):
    # Let a=nu^3/(32 C)^4. tau = a/(M+F)^4. The lower bound is
    # M^4*tau/(W+tau) = a/(W*(1+F/M)^4+a/M^4).
    m, f, a, w, z = map(Poly, "mfawz")
    denominator = w*(m+f)**4 + overlap*a
    identity(m**4*a * (w*(m+f)**4 + a), a*m**4 * denominator,
             "window denominator")
    # At z=1/M the denominator below has positive constant W and
    # strictly higher powers of z. Check the cleared reciprocal identity.
    reciprocal = w*(1+f*z)**4 + a*z**4
    cleared = Poly({})
    for k, v in reciprocal.c.items():
        deg = k.count("z")
        require(deg <= 4, "reciprocal degree")
        cleared += Poly({k.replace("z", ""): v}) * m**(4-deg)
    identity(cleared, denominator, "tail normalization")
    identity(Poly({k: v for k, v in reciprocal.c.items() if "z" not in k}),
             w, "limiting denominator")
    require(all(v > 0 for v in reciprocal.c.values()), "tail positivity")


def dyadic(fourth=4, bound=Q(5, 27)):
    # M=F+h. On [M,2M], (z+F)^4 <= (3M)^4. Check coefficientwise
    # after expanding in nonnegative F,h. The integrated numerator is
    # (2M)^4-M^4, since the layer-cake integrand is 4 z^3.
    f, h = map(Poly, "fh")
    m = f+h
    slack = (3*m)**4 - (2*m+f)**4
    require(all(v >= 0 for v in slack.c.values()), "dyadic denominator")
    mass = (2*m)**fourth - m**fourth
    identity(mass, 15*m**4, "fourth-power shell")
    require(Q(15, 3**4) >= bound > 0, "singular shell bound")
    return bound


def binomial_induction(cross=2):
    # K_{n+1}=K_n+Bernoulli(p), independent. Induct on n.
    n, p, r = map(Poly, "npr")

    def moment2(k):
        return k*p*(1-p)+(k*p)**2

    identity(moment2(0), 0, "moment base")
    identity((1-p)*n*p + p*(n*p+1), (n+1)*p, "binomial mean")
    identity((1-p)*moment2(n) + p*(moment2(n)+cross*n*p+1),
             moment2(n+1), "binomial second moment")
    # Multiply Var(Z) <= R0^2/n by n^2. Remainder is a square.
    identity(r*r*n - (2*r)**2*(moment2(n)-(n*p)**2),
             n*(r*(1-2*p))**2, "coordinate variance")


def detector_budget(factor=64, claimed=Q(105, 128), width=Q(1, 2)):
    # Classify grid points at width * eta. Two possible errors.
    require(0 < width < 1 and factor > 0, "threshold")
    false_g = 1/(factor*width**2)
    false_e = 1/(factor*(1-width)**2)
    require(max(false_g, false_e) <= Q(1, 16), "detector risk")
    actual = energy()*(1-false_e)
    require(actual >= claimed, "observable lower bound")
    require(false_g < Q(1, 8) < Q(1, 4) < Q(3, 4) < claimed, "exit levels")
    require(claimed-Q(1, 8) >= Q(89, 128), "restart gap")
    return false_g, actual, actual-false_g


# Concrete tensor-product test on a pair of boxes, with no sampling.
# R0=1, eta=1, two coordinates. G-box and E-box below are test inputs.
G_BOX = (Q(-1, 2), Q(-3, 8))
E_BOX = (Q(3, 8), Q(1, 2))


def sqdist(t, box):
    lo, hi = box
    return max(lo-t, 0, t-hi)**2


def peaks(n, box):
    # Each univariate Bernstein term peaks on the parameter interval
    # at k/n clipped to that interval. Endpoints use the 0^0 = 1 convention.
    left, right = [(v+1)/2 for v in box]
    weights = []
    for k in range(n+1):
        arg = max(left, min(right, Q(k, n)))
        weights.append(comb(n, k)*arg**k*(1-arg)**(n-k))
    return weights


def box_check(n=128, damage=None):
    require(2*(E_BOX[0]-G_BOX[1])**2 >= 1, "projected margin")
    require(n >= 64*2, "grid degree")
    d2 = [sqdist(-1 + Q(2*k, n), G_BOX) for k in range(n+1)]
    g, e = peaks(n, G_BOX), peaks(n, E_BOX)
    high_g = Q(0)
    low_e_error = Q(0)
    count = 0
    for i in range(n+1):
        for j in range(n+1):
            label = (d2[i]+d2[j] >= Q(1, 4))
            if damage == "high" and i <= n//2 and j <= n//2:
                label = True
            if damage == "low" and i >= n//2 and j >= n//2:
                label = False
            if label:
                high_g += g[i]*g[j]
                count += 1
            else:
                low_e_error += e[i]*e[j]
    require(high_g <= Q(1, 16), "G-box upper bound")
    require(low_e_error <= Q(1, 16), "E-box lower bound")
    return (n+1)**2, count, high_g, low_e_error


def upper(value):
    # Outward rounding for display only.
    scale = 10**12
    return str(-((-value.numerator*scale)//value.denominator)) + "/10^12"


def negative_controls():
    bad = (
        ("omit force cost", lambda: energy(force_cost=0), "Young remainder"),
        ("lower norm cutoff", lambda: energy(cutoff=3), "bad-time budget"),
        ("oversize lifespan", lambda: mild(scale=12), "mild ball"),
        ("wrong smoothing power", lambda: mild(exponent=Q(2, 3)), "kernel power"),
        ("erase extra window", lambda: tail(overlap=0), "window denominator"),
        ("replace fourth moment by third", lambda: dyadic(fourth=3),
         "fourth-power shell"),
        ("overstate singular shell", lambda: dyadic(bound=Q(1, 5)),
         "singular shell bound"),
        ("lose binomial cross term", lambda: binomial_induction(cross=1),
         "binomial second moment"),
        ("weaken degree condition", lambda: detector_budget(factor=63),
         "detector risk"),
        ("move labeling threshold", lambda: detector_budget(width=Q(1, 3)),
         "detector risk"),
        ("overstate window mean", lambda: detector_budget(claimed=Q(106, 128)),
         "observable lower bound"),
        ("mislabel G quadrant", lambda: box_check(damage="high"),
         "G-box upper bound"),
        ("mislabel E quadrant", lambda: box_check(damage="low"),
         "E-box lower bound"),
    )
    for name, test, expected in bad:
        try:
            test()
        except Rejection as err:
            require(str(err) == expected, "unexpected rejection for " + name)
            print("REJECT", name, "-", expected)
        else:
            raise Rejection("bad control accepted - " + name)
    print("PASS", len(bad), "of", len(bad), "negative controls rejected")


def main():
    print("PC-004399 | exact quantitative checks")
    print("PASS time fraction with V norm <= 4F at least", energy())
    beta, image, lip = mild()
    print("PASS mild beta", beta, "image/r <=", image, "Lipschitz <=", lip)
    tail()
    print("PASS normalized lower tail constant nu^3/((32*C)^4*W)")
    print("PASS singular interval fourth moment per dyadic shell >=",
          dyadic(), "* nu^3/(32*C)^4")
    binomial_induction()
    print("PASS binomial induction and coordinate variance remainder")
    g, e, gap = detector_budget()
    print("PASS G <=", g, "E mean >=", e, "stationary gap >=", gap)
    print("PASS restart gap >=", e-Q(1, 8))
    grid, selected, hi, err = box_check()
    print("PASS rational box example - grid", grid, "selected", selected)
    print("PASS example sup p on G-box <=", upper(hi))
    print("PASS example sup (1-p) on E-box <=", upper(err))
    negative_controls()
    print("PASS quantitative certificates only. See proof.md for PDE arguments.")


if __name__ == "__main__":
    main()
