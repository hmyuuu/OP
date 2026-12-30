"""Finite certificates for proof.md. Pure integer and rational arithmetic.

No imports from the workspace. No floating point, network, randomness or workers.
This checks algebra and inequality margins, not the analytic theorems in the text.
"""
from fractions import Fraction as Q
from collections import namedtuple


def dyadic(k):
    return Q(2) ** k


class Failure(Exception):
    pass


def check(condition, name):
    if not condition:
        raise Failure(name)


# Polynomials over Q, with a sorted string of variable names for each monomial.
# All indeterminates are single letters. Equality after normalization is exact.
class Poly(dict):
    def __init__(self, value):
        if isinstance(value, str):
            value = {value: 1}
        elif not isinstance(value, dict):
            value = {"": value}
        super().__init__((key, Q(v)) for key, v in value.items() if v)

    def __add__(self, other):
        terms = dict(self)
        for k, a in Poly(other).items():
            terms[k] = terms.get(k, 0) + a
        return Poly(terms)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        terms = {}
        for k, a in self.items():
            for j, b in Poly(other).items():
                key = "".join(sorted(k + j))
                terms[key] = terms.get(key, 0) + a * b
        return Poly(terms)

    __rmul__ = __mul__

    def __pow__(self, n):
        check(isinstance(n, int) and n >= 0, "polynomial degree")
        out = Poly(1)
        for _ in range(n):
            out = out * self
        return out

    def derivative(self, v):
        return Poly({k.replace(v, "", 1): a * k.count(v)
                     for k, a in self.items() if v in k})


def constants():
    def atan_bounds(d):
        # Even number of terms, so next term is positive.
        lo = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(24))
        return lo, lo + Q(1, 49*d**49)

    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pi_lo, pi_hi = 16*a - 4*d, 16*b - 4*c
    # 2 * atanh(1/3), successive terms have ratio less than 1/9.
    log_lo = 2*sum(Q(1, (2*j+1)*3**(2*j+1)) for j in range(24))
    log_hi = log_lo + Q(2, 49*3**49)*Q(9, 8)
    check(Q(314, 100) < pi_lo < pi_hi < Q(22, 7), "pi bounds")
    check(Q(69, 100) < log_lo < log_hi < Q(70, 100), "log bounds")
    return pi_lo, pi_hi, log_lo, log_hi


PI_LO, PI_HI, LOG_LO, LOG_HI = constants()
Params = namedtuple("Params", "phase schur width rate eta alpha_num tau delta "
                               "cutoff residue pole_sign exponent")
BASE = Params(1, 2, 4, dyadic(-943), dyadic(-2500), 3, dyadic(-10000),
              dyadic(-10003), 2, 2, 1, dyadic(-10004))


def packet(c):
    # Local linear-quadratic identities suffice in each Cartesian coordinate.
    r, x, y, t, w = map(Poly, "rxytw")
    check(r*(w-x)**2 + (1-r)*(w-y)**2 ==
          (w-r*x-(1-r)*y)**2 + r*(1-r)*(x-y)**2, "square completion")
    check(-(x**2+y**2+(x-y)**2) == -2*(x**2+y**2)+2*x*y,
          "shifted Gaussian")
    # a=A/N, b=B/N, ell=t, D=B/A. Clear the common denominators.
    A, B, N = 2*t, 1-t**2, 1+t**2
    check(A**2+B**2 == N**2 and B+A*t == N and A*t == N-B,
          "circle parametrization")
    mixed = (A*N*t + B*(N-B))*(x-y)**2 + A**2*(x+y)**2
    check(mixed == 2*A**2*(x**2+y**2), "mixed real part")
    check(c.phase*B*(x-y)*(x+y) == B*(x**2-y**2), "mixed phase")
    lhs = B**2*(x-y)**2 + A**2*(x+y)**2
    rhs = (B**2-A**2)*(x-y)**2 + c.schur*A**2*(x**2+y**2)
    check(lhs == rhs and (Q(10)-Q(1, 10))/4 >= 2, "Schur split")
    check(2*8 == 4**2 and 4 == 2**2, "norm constants")
    # Top boundary of inverse strip, w=x+i/2.
    R = x**2+Q(1, 4)
    check(x**2+(R-Q(1, 2))**2 == R**2 and 12-Q(1, 48) >= 10,
          "circle image")


def window(c):
    # The magnitude of 1 - tanh(pi*y/2) lies in (exp(-pi*y),2exp(-pi*y)).
    check(102*PI_HI < 468*LOG_LO and 100*PI_LO > 422*LOG_HI,
          "boundary band")
    eps = dyadic(-497)
    check(0 < c.tau/2 + 2*dyadic(-500) < eps/2 < 1, "dilation size")
    check((1-dyadic(-421))/102 > Q(1, 104) and
          (1+eps)/100 < Q(1, 99) and dyadic(-468)-eps > dyadic(-470),
          "window inclusion")
    a_lo, a_hi, d_hi = Q(1, 104), Q(1, 99), dyadic(-420)
    # x=1/(a+d^2/a), y=d/(a^2+d^2).
    check(a_hi+d_hi**2/a_lo < Q(1, 98) and 2*d_hi < a_lo**2 and
          a_hi**2+d_hi**2 < 1, "inverse strip")
    k = Q(c.width)
    check(k > 0 and k/2 < PI_LO and k-k**3/24 >= 1, "sine barrier")
    check((470+5)*LOG_HI < k*(98-12) and k/32 <= Q(1, 8),
          "barrier attenuation")
    check(0 < c.rate <= Q(3, 8)*dyadic(-940) and a_hi < 1-c.rate,
          "window rate")


def tilt(c):
    # Clear the common denominator 1-P0 in the endpoint data.
    z, t, A, B, e = map(Poly, "ztabe")
    check(-4+(c.alpha_num+z) == -(1-z) and
          4*(1+z)-2*(c.alpha_num+z) == -2*(1-z), "tilt endpoint jets")
    denom = (A-B*t)**2 + e**2*t
    check(denom - t*denom.derivative("t") == A**2-B**2*t**2,
          "tilt derivative")
    # P0 > 1-2^-420. Over a unit step 1-t decreases by >4
    # in ratio since exp(pi)>16 and exp(pi*y)>=1.
    check(PI_LO > 4*LOG_HI and Q(3, 4)*dyadic(-468) > dyadic(-470),
          "band separation")
    lo = 1-dyadic(-420)
    check(lo > Q(1, 2) and (3+lo) > 8*(1-lo), "alpha lower bound")
    C, eta = dyadic(471), c.eta
    check(0 < eta < 1 and C*2/eta < dyadic(3000), "peak height")
    # 1/kappa < 2, t<=4y^2. Error in the quadratic upper bound.
    check(C*2*eta*4*dyadic(940) < 1, "off-band tilt")
    check(C*2*eta*8*8*dyadic(1880) < 1, "left slope")
    # Right denominator >= eta^2/4, before squaring.
    common = C*2*eta*8/(eta**2/4)**2
    check(common*8 < dyadic(8000) and common*4*PI_HI < dyadic(8002),
          "right slope")
    check(0 < c.tau*dyadic(3000) < min(c.rate, dyadic(-500)),
          "arc wins over perturbation")


def contours(c):
    tau, delta = c.tau, c.delta
    check(0 < tau < 1 and 0 < delta < 1 and
          (1+tau/2)*(1-delta) > 1+tau/4, "gap after dilation")
    # sqrt(2)<3/2 and q^2<=1+tau.
    check(Q(3, 2)**2 > 2 and (1+tau)*Q(5, 6) < Q(9, 10),
          "pole range")
    check(PI_HI**2 < 12 and 1-8*(1+c.cutoff*tau)/PI_LO**2 > Q(1, 10),
          "left geometric margin")
    check(8-c.cutoff*PI_HI**2/6 >= 4 and 4-c.cutoff*PI_HI**2/12 > 0,
          "right curvature and tail")
    check(Q(1, 10*(1+10000**2)) > tau*dyadic(8000) and
          10000*PI_LO > 8002*LOG_HI, "slope absorption")
    check(c.cutoff == 2 and 1/(1+c.cutoff*tau)-1 < 0, "cutoff derivative")
    # Log variables for Z(c), q, v, and real phase at h.
    z, q, v, L = map(Poly, "zqvl")
    check(2*q + (L+z) - (2*q+z-2*v) == L+c.residue*v,
          "residue normalization")
    # Same log-variable convention for Fourier inversion.
    check(2*q+2*(v-q)-z+(L+z) == L+2*v, "Fourier normalization")
    # Residue comparison in (18). Use independent nonnegative symbols
    # a=L(r_X), b=Z(r_X), d=Z(h)-b and x=pX when r_X<h.
    a, b, d, x = map(Poly, "abdx")
    slack = L+(a-x*b)-(L-c.pole_sign*x*(b+d))
    check(slack == a+x*d and all(k > 0 for k in slack.values()),
          "pole comparison")
    # Decompose the tangent-line remainder at the energy cutoff.
    t, u, r = map(Poly, "tur")
    check(t*u-r == (t-r)*u-r*(1-u), "tail tangent")
    m = Poly("m")
    check(2*m-1 == 2*(m-Q(1, 2)), "radial Jacobian")
    # m(v^-2-1) <= 2 for v>=1-1/(4m), m>=1.
    # Clear (4m-1)^2 and express as a polynomial in m-1.
    M = m+1
    lower = 2*(4*M-1)**2 - M*((4*M)**2-(4*M-1)**2)
    check(lower.get("", 0) > 0 and all(a >= 0 for a in lower.values()),
          "peak interval")
    check(1/Q(9, 10)-1 == Q(1, 9), "low scale decay")
    # sigma^2=e/(2*pi) after rescaling the diameter to sqrt(n)/pi.
    # Clear 4*n*pi^2 from the squared root-volume limit, with E=e.
    n, pi, E = map(Poly, "npe")
    check(2*pi*E*n == 4*n*pi*Q(1, 2)*E and
          0 < c.exponent <= delta/(2*LOG_HI), "packing exponent")


GROUPS = [(packet, "packet overlap, weighted norm and Schur algebra"),
          (window, "inverse strip, damping and open cancellation window"),
          (tilt, "tilt endpoints, both slopes and arc margins"),
          (contours, "dilation, saddle, tail, pole and density conversion")]


def verify(params, report=False):
    for group, label in GROUPS:
        group(params)
        if report:
            print("PASS", label)


def main():
    print("PC-11366 | exact finite checks (integers and fractions)")
    print("PASS rational enclosures for pi and log(2)")
    verify(BASE, True)
    controls = [
        ("phase", -1, "mixed phase"),
        ("schur", 1, "Schur split"),
        ("width", 3, "barrier attenuation"),
        ("rate", dyadic(-900), "window rate"),
        ("eta", dyadic(-1500), "left slope"),
        ("alpha_num", 4, "tilt endpoint jets"),
        ("tau", dyadic(-7900), "slope absorption"),
        ("delta", dyadic(-9999), "gap after dilation"),
        ("cutoff", 4, "right curvature and tail"),
        ("residue", 1, "residue normalization"),
        ("pole_sign", -1, "pole comparison"),
        ("exponent", dyadic(-10002), "packing exponent"),
    ]
    for key, value, expected in controls:
        try:
            verify(BASE._replace(**{key: value}))
        except Failure as exc:
            if str(exc) != expected:
                raise
            print("REJECT", key, "-", expected)
        else:
            raise Failure("mutation accepted: "+key)
    print("PASS all", len(controls), "negative controls rejected as expected")
    print("Certified finite margins: tau=2^-10000, delta=2^-10003, exponent gain >= 2^-10004")
    print("Analytic proof and asymptotic quantifiers require expert review.")


if __name__ == "__main__":
    main()
