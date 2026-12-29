"""Finite certificates for PC-6158, the iterated closed-shell limit.

Standard library only. No file access, network, floats, parallelism or external data.
Run without arguments for all checks. With --mutate NAME the selected
false variant must exit unsuccessfully.
"""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import combinations, product
import sys


class Rejected(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Rejected(label)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def solve(a, b):
    """Exact Gauss-Jordan elimination."""
    mat = [[Q(v) for v in row] + [Q(y)] for row, y in zip(a, b)]
    for i in range(len(mat)):
        j = next(j for j in range(i, len(mat)) if mat[j][i])
        mat[i], mat[j] = mat[j], mat[i]
        mat[i] = [v / mat[i][i] for v in mat[i]]
        for j in range(len(mat)):
            if i != j:
                mat[j] = [x - mat[j][i] * y for x, y in zip(mat[j], mat[i])]
    return [row[-1] for row in mat]


def tangent(mut=""):
    # Test the constrained quadratic identity in a non-orthonormal metric.
    # D has a zero column for the double, plus a singles kernel.
    a = (2, 3, 5, 7, 11)
    d = ((1, 2, -1, 0, 0), (0, 1, 1, -2, 0))
    for j in range(1, 9):
        force = [i ** 2 - j * i - 1 for i in range(1, 6)]
        g = [Q(-v, w) for v, w in zip(force, a)]
        gram = [[sum(Q(u * v, w) for u, v, w in zip(r, s, a))
                 for s in d] for r in d]
        lmb = solve(gram, [dot(r, g) for r in d])
        p = [dot(r, lmb) / w for r, w in zip(zip(*d), a)]
        y = [u - v for u, v in zip(g, p)]
        require(all(dot(r, y) == 0 for r in d) and p[-1] == 0, "constraint")
        norm = lambda v: sum(w * x * x for w, x in zip(a, v))
        energy = lambda v: norm(v) + (1 if mut == "linear" else 2) * dot(force, v)
        require(energy(g) - energy(p) == energy(y) == -norm(y), "quadratic sign/factor")
    # Density restoration in the presence of a nonnormalized double.
    for s in (Q(1, 11), Q(2, 31)):
        base, double = (1, 4, 3), (4, 2, 10)
        norm2 = Q(sum(double), sum(base))
        weight = 1 - s*s*norm2
        det = [(v - s*s*w) / (1 if mut == "radius" else weight)
               for v, w in zip(base, double)]
        require(sum(det) == sum(base) and
                all(weight*x + s*s*w == v for x, v, w in zip(det, base, double)),
                "density normalization")


def spin(mut=""):
    # Enumerate the two spin assignments on each of four ordered indices.
    c = [0, 0, 0]
    for a, b, i, j in product(range(2), repeat=4):
        u = int(a == i and b == j)
        v = int(a == j and b == i)
        c[0] += u*u
        c[1] += v*v
        c[2] -= 2*u*v
    weight = Q(1, 2 if mut == "ordered" else 4)
    interference = -2 if mut == "swap" else -1
    require(((c[0]+c[1])*weight, c[2]*weight) == (2, interference),
            "spin multiplicities")
    # Independent check by exterior pairs, unrestricted ordered spatial sums.
    def element(a, b, i, j):
        return (1+a*i+b*j)**2 + 3*(a*j+b*i) + 2*a*b*i*j

    holes = list(product(range(3), range(2)))
    particles = list(product(range(1, 5), range(2)))
    wedge = 0
    for (i, si), (j, sj) in combinations(holes, 2):
        for (a, sa), (b, sb) in combinations(particles, 2):
            v = ((sa == si and sb == sj)*element(a, b, i, j)
                 - (sa == sj and sb == si)*element(a, b, j, i))
            wedge += Q(v*v, 1+a+b+i+j)
    spatial = 0
    for a, b, i, j in product(range(1, 5), range(1, 5), range(3), range(3)):
        v = element(a, b, i, j)
        spatial += Q(v*(2*v + interference*element(a, b, j, i)), 1+a+b+i+j)
    require(spatial == wedge, "unordered exterior contraction")
    return (c[0]+c[1])*weight


def traces(mut=""):
    # A finite real spectral representation of (21). Distinct edge weights
    # prevent extra permutation symmetries. Compare the four endpoint sum
    # with a separate direct computation in the orbital basis.
    sites = range(4)
    occ, virt = (0, 1), (2, 3)
    # Householder reflection I - 2 v v^T / (v^T v) for v=(1,2,3,4).
    orbitals = [[int(i == j) - Q((i+1)*(j+1), 15) for i in sites] for j in sites]
    require(all(dot(orbitals[i], orbitals[j]) == int(i == j)
                for i, j in product(sites, repeat=2)), "orbital basis")
    v = [[Q(1, 1+abs(x*x-y*y)) for y in sites] for x in sites]
    weights = ((1, 3), (2, 5), (7, 1), (5, 3))

    def kernel(indices, w):
        return [[sum(c*orbitals[i][x]*orbitals[i][y] for c, i in zip(w, indices))
                 for y in sites] for x in sites]

    a, b, c, d = [kernel(indices, w)
                  for indices, w in zip((occ, occ, virt, virt), weights)]
    direct = crossed = 0
    for x, y, u, z in product(sites, repeat=4):
        base = v[x][y]*v[u][z]*c[x][u]*d[y][z]
        direct += base*a[x][u]*b[y][z]
        crossed += base*a[x][z]*b[y][u if mut != "edge" else z]

    def matrix(i, j, k, l):
        f, g, s, t = [orbitals[m] for m in (i, j, k, l)]
        return sum(v[x][y]*f[x]*g[y]*s[x]*t[y] for x, y in product(sites, repeat=2))

    first = second = 0
    for i, j, k, l in product(occ, occ, virt, virt):
        entry = matrix(i, j, k, l)
        w = weights[0][i]*weights[1][j]*weights[2][k-2]*weights[3][l-2]
        first += w*entry**2
        second += w*entry*matrix(j, i, k, l)
    require(first != second and (first, second) == (direct, crossed),
            "four endpoint contractions")


def lag(n, alpha):
    return [Q((-1)**j * comb(n+alpha, n-j), factorial(j)) for j in range(n+1)]


def add_square(acc, p, offset=0, weight=1):
    for i, x in enumerate(p):
        for j, y in enumerate(p):
            acc[i+j+offset] += weight*x*y


def shells(mut=""):
    # Coefficientwise, not at sample radii. Also integrate the shell diagonal.
    for n in range(1, 21):
        radial = [Q(0)]*(2*n-1)
        partial = radial.copy()
        for l in range(n):
            weight = Q((2*l+1) * factorial(n-l-1), factorial(n+l))
            add_square(radial, lag(n-l-1, 2*l+1), 2*l, weight)
            if not (mut == "shell" and l == n-1):
                add_square(partial, lag(l, 0))
        require(radial == partial, "Laguerre shell identity")
        trace = sum(c*factorial(i+2) for i, c in enumerate(partial)) / (2*n)
        require(trace == n*n, "hydrogenic degeneracy")
    for m in range(1, 129):
        h = Q(1, m)
        gap = (1 - Q(m, m+1)**2)/2
        require(3*h/8 <= gap < h, "closed-shell gap")
        require(2*sum(j*j for j in range(1, m+1)) ==
                m*(m+1)*(2*m+1)//3, "closed-shell count")


class Powers:
    """A monomial in h, t, R. Exponents are rational."""
    def __init__(self, h, t, r):
        self.x = tuple(map(Q, (h, t, r)))

    def __mul__(self, other):
        return Powers(*(x+y for x, y in zip(self.x, other.x)))

    def __truediv__(self, other):
        return self * other**-1

    def __pow__(self, n):
        return Powers(*(x*n for x in self.x))


def scales(mut=""):
    h, t, r = Powers(1, 0, 0), Powers(0, 1, 0), Powers(0, 0, 1)
    ell = h/t
    kernel = (t**2)/(h**3)
    volume = ell**(8 if mut == "volume" else 9)
    require((h**5/t*volume/ell**2*kernel**4).x == (0, 0, 0), "trace Jacobian")
    require((kernel**2*ell**3).x == (-3, 1, 0), "row mass")
    # Equations (8)-(10). Logarithmic factors above t=1 are kept separately.
    def bounds(a, l2sq, mixed):
        base = h**5/t/h**6
        near = base*a*l2sq
        first = base*h**2/(t**2*a)*mixed
        second = base*h**4/(t**2*a**3)*l2sq
        return tuple(x.x for x in (near, first, second))
    require(bounds(r*ell, t**2, t**2) == ((0, 0, 1), (0, 0, -1), (0, 2, -3)),
            "near and commutator exponents")
    high = bounds(h/t**Q(1, 2), t**0, t)
    require(high == ((0, Q(-3, 2), 0),)*3, "high energy summability")
    # Radial powers in the mixed norm of the two diagonal densities.
    for p, extra in ((Q(3, 2), 1), (Q(3), 0)):
        low = (Q(1, 2)+extra)*p
        high = (Q(3, 2)+extra)*p
        require(low < 3 < high and (high-3)/p == Q(1, 2), "radial integrability")


class PiTerm:
    """Exact coefficient times a formal integer power of pi."""
    def __init__(self, c, power=0):
        self.c, self.power = Q(c), power

    def __mul__(self, b):
        if not isinstance(b, PiTerm):
            b = PiTerm(b)
        return PiTerm(self.c*b.c, self.power+b.power)

    __rmul__ = __mul__

    def __pow__(self, k):
        return PiTerm(self.c**k, self.power*k)

    def __truediv__(self, b):
        if not isinstance(b, PiTerm):
            b = PiTerm(b)
        return self * b**-1

    def check(self, c, power, msg):
        require((self.c, self.power) == (c, power), msg)


def gamma_half(n):
    # Gamma(n+1/2) / sqrt(pi)
    return Q(factorial(2*n), 4**n * factorial(n))


def normalization(mut=""):
    pi = PiTerm(1, 1)
    sphere = 4*pi
    fourier = (2*pi)**-3
    moments = []
    for power in (1, 3):
        # r=2s, r^2 dr=8 s^2 ds, k^power=((1-s)/s)^(power/2)
        a, b = (5-power)//2, (power+1)//2
        integral = sphere*8*pi*gamma_half(a)*gamma_half(b)/factorial(a+b)
        integral.check(2, 2, "beta integral")
        moments.append(integral)
    (moments[0]*sphere*fourier).check(1, 0, "scaled shell mass")
    particle_mass = 2*sphere*fourier*moments[1]/3
    particle_mass.check(Q(2, 3), 0, "spinful phase volume")
    kernel = sphere*fourier
    pair = kernel**2 / (1 if mut == "average" else 2)
    # Positive radii carry half the real Fourier mass.
    (pair*sphere*pi).check(kernel.c, kernel.power, "row Plancherel")
    transformed = pair*sphere*(pi/2)
    transformed.check(Q(1, 4), -2, "radial sine transform")
    coulomb = (2 if mut == "coulomb" else 4)*pi
    direct = sphere*fourier*coulomb**2*transformed**2
    direct.check(Q(1, 2), -4, "Fourier measure")
    # Change variables to X,Y. Denominator contributes -1 and the
    # split lengths and two differentials contribute +4 in k*q.
    require(-4 + 2 + 2 - 1 == -1, "radial logarithm")
    log_power = 1 if mut == "logN" else 3
    prefactor = (direct * spin() * moments[1] / particle_mass / log_power)
    prefactor.check(1, -2, "N log N coefficient before square integral")
    return prefactor.c


def cocycle(mut=""):
    # Work formally in the basis of logarithms of primes 2, 3, 5, 7.
    def vector(n):
        out = []
        for p in (2, 3, 5, 7):
            count = 0
            while n % p == 0:
                n //= p
                count += 1
            out.append(count)
        require(n == 1, "test basis")
        return out
    for a, j in product(range(1, 11), repeat=2):
        sign = 1 if mut == "shift" else -1
        require([x+sign*y for x, y in zip(vector(a*j), vector(a))] == vector(j),
                "reference shift sign")



def atan_reciprocal(q, n):
    # Alternating series, enclosed by adjacent partial sums.
    terms = [Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n+1)]
    a = sum(terms[:-1])
    return min(a, a+terms[-1]), max(a, a+terms[-1])


def constants(mut=""):
    # 4 atan(1/5) - atan(1/239) = pi/4.
    # Tangent identity, with both positive angles in (0, pi/2).
    x, y = Q(1, 5), Q(1, 239)
    for _ in range(2):
        x = 2*x/(1-x*x)
    require((x-y)/(1+x*y) == 1 and x > y, "Machin identity")
    a, b = atan_reciprocal(5, 25)
    c, d = atan_reciprocal(239, 9)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    # log(2)=2 atanh(1/3), remainder bounded by a geometric series.
    n = 38
    log_lo = 2*sum(Q(1, (2*j+1)*3**(2*j+1)) for j in range(n))
    log_hi = log_lo + Q(2, (2*n+1)*3**(2*n+1))*Q(9, 8)
    require(3 < pi_lo < pi_hi < 4 and 0 < log_lo < log_hi < 1,
            "elementary constants")
    require(max(pi_hi-pi_lo, log_hi-log_lo) < Q(1, 10**34), "tail precision")
    # Independently bracket integral of s/(1+s) on [0,1] using
    # concavity, uniform trapezoidal lower and midpoint upper sums.
    m = 512
    lower = (Q(1, 4)+sum(Q(j, m+j) for j in range(1, m)))/m
    upper = sum(Q(2*j+1, 2*m+2*j+1) for j in range(m))/m
    factor = Q(1 if mut == "triangle" else 2, 3)
    i_lo, i_hi = factor*(1-log_hi), factor*(1-log_lo)
    require(Q(2, 3)*lower <= i_lo <= i_hi <= Q(2, 3)*upper,
            "square integral bracket")
    factor = normalization()
    lo, hi = factor*i_lo/pi_hi**2, factor*i_hi/pi_lo**2
    require(Q("0.020727127246436596") < lo < hi < Q("0.020727127246436597"),
            "coefficient enclosure")
    return (pi_lo, pi_hi), (log_lo, log_hi), (lo, hi)


def decimal_interval(pair, digits=20):
    # Scale endpoints, floor left, ceil right. Never convert to float.
    a, b = pair
    unit = 10**digits
    def fmt(n):
        return str(n//unit) + "." + str(n % unit).zfill(digits)
    return "[" + fmt(a*unit//1) + ", " + fmt(-((-b*unit)//1)) + "]"


CONTROLS = {
    "linear": (tangent, "quadratic sign/factor"),
    "radius": (tangent, "density normalization"),
    "ordered": (spin, "spin multiplicities"),
    "swap": (spin, "spin multiplicities"),
    "edge": (traces, "four endpoint contractions"),
    "shell": (shells, "Laguerre shell identity"),
    "volume": (scales, "trace Jacobian"),
    "average": (normalization, "row Plancherel"),
    "coulomb": (normalization, "Fourier measure"),
    "logN": (normalization, "N log N coefficient before square integral"),
    "triangle": (constants, "square integral bracket"),
    "shift": (cocycle, "reference shift sign"),
}


def main():
    if len(sys.argv) != 1:
        if len(sys.argv) != 3 or sys.argv[1] != "--mutate" or sys.argv[2] not in CONTROLS:
            raise SystemExit("usage: verify_all.py [--mutate NAME]")
        name = sys.argv[2]
        try:
            CONTROLS[name][0](name)
        except Rejected as exc:
            raise SystemExit("REJECT " + name + " | " + str(exc)) from None
        return
    print("PC-6158 | finite checks for the iterated closed-shell limit")
    for check, label in (
        (tangent, "quadratic projection and density restoration"),
        (spin, "spin contractions and antisymmetric pair sum"),
        (traces, "direct and crossed traces in spatial and spectral bases"),
        (shells, "shell polynomials and traces n=1..20, counts and gaps m=1..128"),
        (scales, "two length scales, radial bounds and dyadic powers"),
        (normalization, "phase volumes, row mass, Fourier and logarithm factors"),
        (cocycle, "integer rescaling law for reference coefficients"),
    ):
        check()
        print("PASS", label)
    for label, pair in zip(("pi", "log(2)", "A_C"), constants()):
        print("BOUND", label, decimal_interval(pair))
    for name, (check, reason) in CONTROLS.items():
        try:
            check(name)
        except Rejected as exc:
            if str(exc) != reason:
                raise
            print("REJECT", name, "|", reason)
        else:
            raise RuntimeError("undetected mutation " + name)
    print("PASS all finite checks |", len(CONTROLS), "negative controls rejected")
    print("Analytic limits require the proof. The neutral limit is open.")


if __name__ == "__main__":
    main()
