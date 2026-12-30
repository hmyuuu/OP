"""Finite algebra and enclosures for PC-15894. No files, random inputs or network."""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, isqrt


class Failure(Exception):
    pass


def require(condition, key):
    if not condition:
        raise Failure(key)


# Rational univariate polynomials in ascending order.
class Poly:
    def __init__(self, *coeff):
        terms = list(map(Q, coeff)) or [Q(0)]
        while len(terms) > 1 and terms[-1] == 0:
            terms.pop()
        self.c = tuple(terms)

    @staticmethod
    def of(other):
        return other if isinstance(other, Poly) else Poly(other)

    def __eq__(self, other):
        return self.c == self.of(other).c

    def __add__(self, other):
        other = self.of(other)
        return Poly(*(sum((p[i] for p in (self.c, other.c) if i < len(p)), Q(0))
                      for i in range(max(len(self.c), len(other.c)))))

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-a for a in self.c))

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        a, b = self.c, self.of(other).c
        out = [Q(0)] * (len(a) + len(b) - 1)
        for i, s in enumerate(a):
            for j, t in enumerate(b):
                out[i + j] += s*t
        return Poly(*out)

    __rmul__ = __mul__

    def __truediv__(self, c):
        return self * (1/Q(c))

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "power")
        result = Poly(1)
        for _ in range(n):
            result *= self
        return result

    def __call__(self, x):
        result = Q(0)
        for c in reversed(self.c):
            result = result*x + c
        return result

    def diff(self):
        return Poly(*(i*a for i, a in enumerate(self.c) if i))

    def primitive(self):
        return Poly(0, *(a/(i+1) for i, a in enumerate(self.c)))

    def integral(self, lo, hi):
        p = self.primitive()
        return p(hi) - p(lo)


X = Poly(0, 1)


def legendre_checks(mutation):
    # All degrees are handled analytically in Appendix A.
    # This finite recurrence test also checks cap normalization and sign.
    prev, p = Poly(1), X
    for j in range(1, 25):
        slope = p.diff()
        require(p(1) == 1 and slope(1) == Q(j*(j+1), 2), "Legendre boundary")
        require(((1-X**2)*slope).diff() + j*(j+1)*p == 0, "Legendre ODE")
        numer = (1-X**2)*slope
        if mutation == "cap sign":
            numer = -numer
        require(j*(j+1)*p.integral(X, 1) == numer, "cap eigenvalues")
        prev, p = p, ((2*j+1)*X*p-j*prev)/(j+1)


def coefficients(mutation):
    c, m = X, (1+X)/2
    require(X.integral(c, 1) == (1-c)*m, "cap mean")
    lam = c*m
    require(((3*X**2-1)/2).integral(c, 1) == (1-c)*lam, "quadrupole")
    # Multiply all martingale covariances by (1-m)^2.
    isotropic = (1-lam)/3
    rank_one = lam - m**2
    claimed = (1+m)*(1-m)/3
    if mutation == "omit covariance subtraction":
        rank_one = lam
    require(isotropic + rank_one/3 == claimed, "bracket")
    # Zero-field second corrector in the traceless quadratic sector.
    require(rank_one == -m*(1-m), "traceless mode")
    response = 1-X**2
    drift_numerator = m*response.integral(-1, 1)/2
    if mutation == "longitudinal response":
        drift_numerator = m*(X**2).integral(-1, 1)/2
    require(drift_numerator == 2*m/3, "drift")
    # 2*k*Sigma_axis*A_axis=D, cleared of denominators.
    require(2*drift_numerator*(1+m) == 4*m*(1+m)/3, "stationary covariance")
    require((m*(1-m)+m**2) == m, "first corrector")


def flux_checks(mutation):
    # s^p -> coefficient of s^(p-2) under the half Laplacian.
    dim = 2 if mutation == "planar Laplacian" else 3
    def radial(p):
        return Q(p*(p-1)+(dim-1)*p, 2)
    require([radial(p) for p in (-1, -2, 1)] == [0, 1, 1], "pair barrier")
    require(Q(-1+dim-1, 2) == Q(1, 2), "log barrier")
    # Concrete C^4 cutoff on 1<=r<=2. End jets vanish up to order 4.
    bump = (X-1)**4*(2-X)**4
    cutoff = 1 - bump.integral(1, X)/bump.integral(1, 2)
    require(cutoff(1) == 1 and cutoff(2) == 0, "cutoff")
    p = cutoff
    for _ in range(4):
        p = p.diff()
        require(p(1) == p(2) == 0, "cutoff jets")
    # r^2[(Delta chi)/r + 2 grad(1/r).grad chi]
    cross = 1 if mutation == "drop half cross term" else 2
    shell = X*cutoff.diff().diff() + 2*cutoff.diff() - cross*cutoff.diff()
    require(shell.integral(1, 2) == 1, "outer flux")
    # C^2 polynomial inner regularization matching 1/r at r=1.
    core = (15-10*X**2+3*X**4)/8
    require((core(1), core.diff()(1), core.diff().diff()(1)) == (1, -1, 2),
            "inner boundary")
    inner = X**2*core.diff().diff()+2*X*core.diff()
    require((inner.integral(0, 1)+shell.integral(1, 2))/2 == 0, "flux balance")
    # Check the radial Hessian contraction for a nontrivial SPD metric.
    # R=B y, M=B B^T, |y|=5.  Hess_R=B^(-T) Hess_y B^(-1).
    B = ((1, 1, 0), (0, 2, 0), (0, 0, 3))
    inv = ((1, -Q(1, 2), 0), (0, Q(1, 2), 0), (0, 0, Q(1, 3)))
    def transpose(a):
        return tuple(zip(*a))
    def mul(a, b):
        return tuple(tuple(sum(x*y for x, y in zip(row, col))
                           for col in transpose(b)) for row in a)
    I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    require(mul(B, inv) == I, "metric inverse")
    metric = mul(B, transpose(B))
    y = (3, 0, 4)
    for p in (-2, -1, 1):
        H = tuple(tuple(p*Q(5)**(p-2)*(I[i][j]+Q((p-2)*y[i]*y[j], 25))
                        for j in range(3)) for i in range(3))
        transformed = mul(mul(mul(transpose(inv), H), inv), metric)
        require(sum(transformed[i][i] for i in range(3))
                == 2*radial(p)*Q(5)**(p-2), "anisotropic Laplacian")


def escape_bounds(mutation):
    # The Fourier majorant, X here denotes r^2.
    a = Q(3) if mutation != "smaller Fourier bound" else Q(2)
    upper = sum(Q((-1)**(k+1)*2**(2*k-1), factorial(2*k))*X**k
                for k in range(1, 4))
    gap = X - (1+X/a)*upper
    require(gap == X**3*(Q(1, 15)-2*X/135), "sinc polynomial")
    require(Q(1, 15)-Q(2, 135)*Q(3, 2) > 0 and
            (1+Q(3, 2)/a) <= Q(3, 2), "sinc ranges")
    # First omitted-tail ratio in the alternating cosine expansion.
    require(Q(4)*Q(3, 2)/(3*4) < 1, "alternation")
    # Average unit-ball Newton potential: interior Poisson equation + boundary.
    pot = Q(1, 2)-X**2/6
    require((X**2*pot.diff()).diff() == -X**2 and pot(1) == Q(1, 3)
            and pot.diff()(1) == -Q(1, 3), "potential")
    avg = (3*X**2*pot).integral(0, 1)
    require(avg == Q(2, 5), "potential average")
    # Two unit-ball caps integrated in axial slices.
    overlap = Q(3, 2)*(1-X**2).integral(X/2, 1)
    require(overlap == (4+X)*(2-X)**2/16, "overlap")
    length_density = X/2 if mutation != "uniform chord" else Poly(Q(1, 2))
    first = (length_density*overlap).integral(0, 2)
    require(first == Q(1, 5), "first return")
    lo = Q(1, 4)/(1+3*avg)
    hi = 1-first
    require((lo, hi) == (Q(5, 44), Q(4, 5)), "escape interval")
    return lo, hi


def pi_interval():
    # Machin identity via tangent addition. 4 atan(1/5) is in (0,pi/2).
    t = Q(1, 5)
    t2 = 2*t/(1-t*t)
    t4 = 2*t2/(1-t2*t2)
    require(0 < t2 < 1 and (t4-Q(1, 239))/(1+t4*Q(1, 239)) == 1, "Machin")
    def atan_bounds(y):
        partial = sum((-1)**k*y**(2*k+1)/(2*k+1) for k in range(16))
        return partial, partial+y**33/33
    a, b = atan_bounds(t)
    c, d = atan_bounds(Q(1, 239))
    return 16*a-4*d, 16*b-4*c


def rate_bounds(escape, mutation):
    # q_a/2 for unit radius, hemisphere. Bound analytic coefficient, not data.
    pl, ph = pi_interval()
    require(3 < pl < ph < Q(22, 7) and ph-pl < Q(1, 10**20), "pi bracket")
    m = Q(1, 2)
    k, D = 2*m/(3*(1-m)), (1+m)/(3*(1-m))
    var = D/(2*k)
    require(var == Q(3, 4), "hemisphere variance")
    result = []
    for vertical in (Q(1), Q(1, 2)):
        det = var**3/vertical
        if mutation == "invert anisotropy":
            det = var**3*vertical
        factor = 1 if mutation == "ordered pairs" else 2
        # |B_1|^2/(64*pi^3 det factor^2) times pi.
        sq_times_pi = Q(16, 9)/(64*det*factor**2)
        require(sq_times_pi == Q(4, 243)*vertical, "rate normalization")
        lo2 = sq_times_pi*escape[0]**2/ph
        hi2 = sq_times_pi*escape[1]**2/pl
        scale = 10**7
        lo = isqrt((lo2.numerator*scale**2)//lo2.denominator)
        hi = 1 + isqrt((hi2.numerator*scale**2)//hi2.denominator)
        require(0 < Q(lo, scale)**2 <= lo2 < hi2 <= Q(hi, scale)**2 < 1,
                "outward rounding")
        result.append("[0.%07d, 0.%07d]" % (lo, hi))
    return result


def scaling(mutation):
    half = Q(1, 2)
    power = Q(1, 4)
    require(2*power == Q(3, 2)-1 and 1-3*power > 0, "Poisson window")
    require(Q(3, 2)-1 == half, "stationary horizon")
    data = [(Q("0.436"), Q("0.92"), Q("1.01"), Q(315, 218)),
            (Q("0.35"), Q("0.86"), Q("1.06"), Q(89, 70))]
    for nu, gamma, z, threshold in data:
        bound = 1 + (3-gamma/nu)*half
        if mutation == "reverse susceptibility scaling":
            bound = 1 + (3+gamma/nu)*half
        require(bound == threshold and z < bound < 2, "shape exponent")
    require(Q("0.78")/Q("0.30") == Q(13, 5) > 2, "planar diagnostic")


def centered_observables(mutation):
    # Permute a nonuniform velocity sample over sites. Its conditional
    # dot products reproduce the diagonal/off-diagonal centering rule.
    vel = [(1, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, -1)]
    n = len(vel)
    mean = tuple(Q(sum(row), n) for row in zip(*vel))
    dot = lambda x, y: sum(a*b for a, b in zip(x, y))
    centered = [tuple(a-b for a, b in zip(v, mean)) for v in vel]
    s2 = 1-dot(mean, mean)
    require(sum(dot(w, w) for w in centered) == n*s2, "velocity variance")
    phase = [(1, 0), (0, 1), (Q(3, 5), Q(4, 5)), (-1, 0)]
    sites = range(n)
    total = tail = Q(0)
    for sample in permutations(centered):
        for i in sites:
            for j in sites:
                weight = dot(sample[i], sample[j])/(n*s2)
                if i != j:
                    tail += weight
                total += weight*dot(phase[i], phase[j])
    require(tail == -factorial(n), "cumulative tail")
    mean_phase = tuple(Q(sum(row), n) for row in zip(*phase))
    prefactor = Q(n, n-1) if mutation != "drop centering factor" else 1
    require(total/factorial(n) == prefactor*(1-dot(mean_phase, mean_phase)),
            "Fourier centering")
    block_power = Q(1, 3)
    require(Q(1, 2)-block_power == block_power/2 == Q(1, 6), "shell powers")


def audit(mutation=None):
    coefficients(mutation)
    legendre_checks(mutation)
    flux_checks(mutation)
    escape = escape_bounds(mutation)
    rates = rate_bounds(escape, mutation)
    scaling(mutation)
    centered_observables(mutation)
    return escape, rates


def main():
    escape, rates = audit()
    print("PC-15894 | Partial Result | exact finite checks")
    print("PASS cap moments, response, covariance, Legendre modes 1..24")
    print("PASS pair and log barriers, anisotropic Hessian, inner/outer flux")
    print("PASS spectral majorant, Newton integral, ball overlap, first return")
    print("Unit radius, hemisphere: %s <= e_1 <= %s" % escape)
    print("Per ell*t, enclosure of q_1/2 for A = I: " + rates[0])
    print("Per ell*t, enclosure of q_1/2 for A = diag(1,1,1/2): " + rates[1])
    print("PASS Poisson powers, shape thresholds 315/218 and 89/70, 2D ratio 13/5")
    print("PASS centered variance, Q(infinity) = -1, Fourier factor, shell powers")
    controls = [
        ("cap sign", "cap eigenvalues"),
        ("omit covariance subtraction", "bracket"),
        ("longitudinal response", "drift"),
        ("planar Laplacian", "pair barrier"),
        ("drop half cross term", "outer flux"),
        ("smaller Fourier bound", "sinc polynomial"),
        ("uniform chord", "first return"),
        ("invert anisotropy", "rate normalization"),
        ("ordered pairs", "rate normalization"),
        ("reverse susceptibility scaling", "shape exponent"),
        ("drop centering factor", "Fourier centering"),
    ]
    for mutation, expected in controls:
        try:
            audit(mutation)
        except Failure as exc:
            if str(exc) != expected:
                raise
            print("REJECT %s (%s)" % (mutation, expected))
        else:
            raise Failure("undetected mutation: " + mutation)
    print("PASS all %d negative controls rejected at designated checks" % len(controls))
    print("Scope: finite identities and bounds only. Analytic limit proofs require review.")


if __name__ == "__main__":
    main()
