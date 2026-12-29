"""Exact algebra and finite combinatorial checks for PC-10651.

No files, network, random input, floating point, subprocesses or threads.
A failed positive check, or a surviving negative control, stops the run.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


class Mismatch(Exception):
    pass


def require(value, where):
    if not value:
        raise Mismatch(where)


class Poly:
    """Sparse polynomial over Q. Keys are sorted tuples of variable names."""
    def __init__(self, terms):
        self.terms = {k: F(v) for k, v in terms.items() if v}

    @staticmethod
    def make(x):
        if isinstance(x, Poly):
            return x
        return Poly({(): x})

    def __eq__(self, other):
        return self.terms == self.make(other).terms

    def __add__(self, other):
        result = self.terms.copy()
        for k, v in self.make(other).terms.items():
            result[k] = result.get(k, 0) + v
        return Poly(result)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = {}
        for k, v in self.terms.items():
            for j, w in self.make(other).terms.items():
                key = tuple(sorted(k + j))
                result[key] = result.get(key, 0) + v*w
        return Poly(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError(n)
        result = Poly.make(1)
        for _ in range(n):
            result = result * self
        return result


def var(name):
    return Poly({(name,): 1})


def jet_ratio(x, inverses, alpha):
    """Twice the coefficient of h^2 in the normalized product T(x+h)/T(x).

    Each input is 1/R_t, or 1/(R_t+7 epsilon) for a shifted product.
    Binomial expansion, with no logarithmic differentiation.
    """
    power = -alpha * F(1, 2)
    linear = quadratic = 0
    for z in inverses:
        b = 2*x*z
        c = z
        one = power*b
        two = power*c + power*(power-1)*b*b*F(1, 2)
        quadratic += two + linear*one
        linear += one
    return 2*quadratic


def derivatives(curvature=2, square=1, trace=-1):
    a, x = var("a"), var("x")
    z = [var("r"+str(i)) for i in range(7)]
    b = sum(z)
    d = sum(w**2 for w in z)
    claimed = trace*a*b + curvature*a*x**2*d + square*a**2*x**2*b**2
    actual = jet_ratio(x, z, a)
    require(actual == claimed, "Taylor product vs log derivatives")
    return len(actual.terms)


def squares(count=7, sign=1):
    z = [var("z"+str(i)) for i in range(7)]
    d = sum(w**2 for w in z)
    gap = sum((v-w)**2 for v, w in combinations(z, 2))
    require(count*d - sum(z)**2 == sign*gap, "seven-term square identity")
    a, t = var("a"), var("t")
    require((-7*a+2*a)+7*a**2 == -a*(5-7*a), "trace coefficient")
    require(5 - 7*F(1, 2)*(1-t) == F(3, 2)+F(7, 2)*t,
            "endpoint sign certificate")
    require(-F(1, 2)*(5-7*F(1, 2))*F(1, 7) == -F(3, 28),
            "constant-field coefficient")
    require((-7*a+2*a)+a**2 == a*(a-5), "lower coefficient")


def radial(dimension=7, order=4, boltzmann=-1):
    a = var("a")
    # Radial derivative formula for r^(-a) and the volume element r^(d-1).
    require((-a)*(-a-1)+(dimension-1)*(-a) == a*(a-5), "radial Laplacian")
    require((dimension-1)-2*order <= -1, "nonintegrable Taylor lower bound")
    require(factorial(order) == 24, "Taylor denominator")
    # Positive factors hbar/a^2 and sum(1/R) stripped off.
    require(boltzmann*F(1, 2)*(-a*(5-7*a)) == F(1, 2)*a*(5-7*a),
            "Boltzmann exponent sign")
    require(4-6 == -2 and 2-1 == 1, "powers of spacing and hbar")


def local_pole(cross_terms=True):
    # Substitute x_i = r*y_i on the collapsing star. The singular part of
    # B_i is 1/r^2. All remaining inverse radii are regular parameters.
    # Compute r^2 times each derivative ratio from the product coefficients.
    a, r = var("a"), var("r")
    # A rational unit direction, with no zero components, via stereography.
    y = [F(2*j, 92) for j in range(1, 7)] + [F(-90, 92)]
    require(sum(t**2 for t in y) == 1, "unit vector")
    total = Poly.make(0)
    for i, v in enumerate(y):
        # r^2/R_o=1, r^2/R_t=r^2*z_t for the six other stars.
        other = [r**2*var("z%d_%d" % (i, j)) for j in range(6)]
        scaled = jet_ratio(v, [1]+other, a)
        if not cross_terms:
            scaled = jet_ratio(v, [1], a) + jet_ratio(v, other, a)
        total += scaled
    pole = Poly({k: v for k, v in total.terms.items() if "r" not in k})
    require(pole == a*(a-5), "isolated star residue")
    require(all(k.count("r") in (0, 2, 4) for k in total.terms),
            "bounded remainder order")
    for i, v in enumerate(y):
        for j in range(6):
            name = "z%d_%d" % (i, j)
            require(total.terms.get(("a", "a", "r", "r", name)) == 2*v*v,
                    "regular-singular cross term")


def torus(side, omit=False):
    sites = list(product(range(side), repeat=3))
    index = {p: i for i, p in enumerate(sites)}
    stars = []
    for p in sites:
        row = [index[p]]
        for axis in range(3):
            for step in (-1, 1):
                q = list(p)
                q[axis] = (q[axis]+step) % side
                row.append(index[tuple(q)])
        stars.append(tuple(row))
    if omit:
        stars[0] = stars[0][:-1]
    require(all(len(set(row)) == 7 for row in stars), "seven distinct neighbors")
    require(len(set(map(frozenset, stars))) == len(sites), "star separation")
    cols = [[] for _ in sites]
    for t, row in enumerate(stars):
        for i in row:
            cols[i].append(t)
    require(all(set(c) == set(r) and len(c) == 7 for c, r in zip(cols, stars)),
            "incidence transpose")
    return stars, cols


def trace(x, stars, cols, a, eps=F(0)):
    inv = [1/(sum(x[j]**2 for j in row)+7*eps) for row in stars]
    return sum(jet_ratio(x[i], [inv[t] for t in col], a)
               for i, col in enumerate(cols))


def unshifted(stars, cols, x, a):
    inv = [1/sum(x[j]**2 for j in row) for row in stars]
    actual = trace(x, stars, cols, a)
    gap = sum(x[i]**2*sum((inv[t]-inv[u])**2 for t, u in combinations(col, 2))
              for i, col in enumerate(cols))
    lower = a*(a-5)*sum(inv)
    upper = -a*(5-7*a)*sum(inv)
    require(actual == upper-a*a*gap, "slice decomposition")
    require(lower <= actual <= upper, "two-sided slice bounds")
    if 0 < a < F(1, 2):
        require(actual < 0, "strict negative trace")
    if a <= 0 or a >= 5:
        require(actual >= 0, "exterior exponent range")
    if len(set(map(abs, x))) == 1:
        require(gap == 0, "constant magnitude equality")
    return gap


def shifted(stars, cols, x, a, divisor=7, origin=1):
    # Direct differentiation in u compared with the rescaled formula (8).
    eps, s = F(1, 3), F(1, 4)
    lam, rho = (s/eps)**2, s*s/eps
    n = len(x)
    u = [s*z for z in x]
    at_zero = trace([F(0)]*n, stars, cols, a, eps)
    require(at_zero == -n*a/eps, "shifted trace at zero")
    actual = (trace(u, stars, cols, a, eps) - origin*at_zero)/2
    q = [sum(x[j]**2 for j in row)/7 for row in stars]
    weights = [1/(1+rho*y) for y in q]
    h = lambda y: y/(1+rho*y)
    total = F(0)
    for i, col in enumerate(cols):
        b = sum(weights[t] for t in col)/7
        d = sum(weights[t]**2 for t in col)/7
        jensen = h(q[i])-sum(h(x[t]**2) for t in stars[i])/7
        require(jensen >= 0 and b*b <= d <= 1, "shifted local bounds")
        total += lam*(a*h(q[i])/2 + x[i]**2*(a*d/divisor+a*a*b*b/2))
    require(actual == total, "shifted Taylor trace vs increment")
    require(actual > 0, "unique minimum off origin")


def scalar_checks(den=32):
    y, t, r = var("y"), var("t"), var("r")
    # Clear denominators of y-h(y), and the bound 1-(1+t)^(-2) <= 2t.
    require(y*(1+r*y)-y == r*y**2, "rational increment")
    require(2*t*(1+t)**2-((1+t)**2-1) == 3*t**2+2*t**3, "shift error")
    # For negative mass, y=sqrt(nu)*x^2, t=|mu|/sqrt(nu).
    require(y**2-t*y*F(1, 2)-(y**2+t*y-t**2)*F(1, 2) ==
            F(1, 2)*(y-t)**2, "negative mass completion")
    require(F(1, 2)*(y**2-y)+F(1, 8) == F(1, 2)*(y-F(1, 2))**2,
            "quartic tail completion")
    require(F(1, 2)*F(1, 4)*F(1, 2)*F(1, 2) >= F(1, den),
            "plateau lower bound")
    a = var("a")
    require(a*F(1, 2)+a*F(1, 7)+a*a*F(1, 2) ==
            a*(F(9, 7)+a)*F(1, 2), "limiting on-site coefficient")
    require(1/(F(1, 2)*(F(9, 7)+F(1, 2))) == F(28, 25), "limiting variance")


def path_bound(odd, edges, weights, remaining, maxlen):
    """Sum over pairings and edge-disjoint simple paths, with rational weights."""
    if not odd:
        return F(1)
    start = min(odd)

    def walk(i, seen, allowed, factor):
        result = F(0)
        if i != start and i in odd:
            result += factor*path_bound(odd-{start, i}, edges, weights, allowed, maxlen)
        if len(seen)-1 < maxlen:
            for e in sorted(allowed):
                u, v = edges[e]
                if i not in (u, v):
                    continue
                j = v if i == u else u
                if j not in seen:
                    result += walk(j, seen | {j}, allowed-{e}, factor*weights[e])
        return result
    return walk(start, {start}, remaining, F(1))


def sign_graph(maxlen=4):
    # A wheel: paths may share a vertex even when their edges are disjoint.
    edges = [(0,1), (1,2), (2,3), (3,0), (4,0), (4,1), (4,2), (4,3)]
    weights = [F(i+1, 17) for i in range(len(edges))]
    vertices = range(5)
    sums = [F(0)]*32
    for mask in range(1 << len(edges)):
        parity, w = 0, F(1)
        for e, (u, v) in enumerate(edges):
            if mask & (1 << e):
                parity ^= (1 << u) | (1 << v)
                w *= weights[e]
        sums[parity] += w
    fourier = [F(0)]*32
    for signs in product((-1, 1), repeat=5):
        w = F(1)
        for (i, j), t in zip(edges, weights):
            w *= 1+t*signs[i]*signs[j]
        for mask in range(32):
            term = w
            for i in vertices:
                if mask & (1 << i):
                    term *= signs[i]
            fourier[mask] += term/32
    require(fourier == sums, "spin sum vs edge subsets")
    for mask, w in enumerate(sums):
        odd = {i for i in vertices if mask & (1 << i)}
        if len(odd) % 2:
            require(w == 0, "odd sign moment")
        else:
            bound = path_bound(odd, edges, weights, set(range(len(edges))), maxlen)
            require(0 <= w/sums[0] <= bound, "edge-disjoint path bound")


def main():
    print("PC-10651 | exact rational checks")
    terms = derivatives()
    squares()
    radial()
    local_pole()
    print("PASS symbolic second derivative (%d monomials), square identity, sign" % terms)
    print("PASS radial coefficient alpha*(alpha-5), r^6 times r^-8 = r^-2")
    print("PASS isolated star residue and 42 regular-singular cross terms")
    print("PASS constant-field endpoint -3/28, action factor hbar/(2*a^2)")
    cases = shifts = 0
    for side in (3, 4, 5):
        stars, cols = torus(side)
        n = len(stars)
        mixed = [F(((17*i+3*i*i+1) % 19)-9, 3) for i in range(n)]
        isolated = [F(1, 13) if i in stars[0] else F(1) for i in range(n)]
        constant = [F((-1)**i*3, 2) for i in range(n)]
        for x in (constant, mixed, isolated):
            for a in (F(-1, 2), F(0), F(3, 8), F(1, 2), F(2), F(5), F(6)):
                gap = unshifted(stars, cols, x, a)
                require(gap > 0 or x is constant, "nonconstant test gap")
                cases += 1
            shifted(stars, cols, x, F(3, 8))
            shifts += 1
    print("PASS periodic 3^3, 4^3, 5^3 | %d raw and %d shifted traces" % (cases, shifts))
    scalar_checks()
    print("PASS shifted error, tail squares, plateau constant 1/32, variance 28/25")
    sign_graph()
    print("PASS sign expansion | 32 sign choices, 256 edge subsets, 16 even boundaries")
    controls = [
        ("reverse log trace", lambda: derivatives(trace=1), "Taylor product"),
        ("halve curvature", lambda: derivatives(curvature=1), "Taylor product"),
        ("drop gradient square", lambda: derivatives(square=0), "Taylor product"),
        ("reverse square remainder", lambda: squares(sign=-1), "seven-term"),
        ("delete one neighbor", lambda: torus(3, True), "seven distinct"),
        ("use six radial dimensions", lambda: radial(dimension=6), "radial Laplacian"),
        ("insufficient exponential order", lambda: radial(order=3), "nonintegrable"),
        ("flip action sign", lambda: radial(boltzmann=1), "Boltzmann"),
        ("drop mixed star terms", lambda: local_pole(False), "regular-singular"),
        ("lose shifted factor of seven",
         lambda: shifted(stars, cols, mixed, F(3, 8), divisor=1), "shifted Taylor"),
        ("omit value at zero",
         lambda: shifted(stars, cols, mixed, F(3, 8), origin=0), "shifted Taylor"),
        ("double plateau lower bound", lambda: scalar_checks(16), "plateau"),
        ("allow only direct paths", lambda: sign_graph(1), "edge-disjoint"),
    ]
    for name, check, reason in controls:
        try:
            check()
        except Mismatch as error:
            require(str(error).startswith(reason), "unexpected rejection of "+name)
            print("REJECT %s | %s" % (name, error))
        else:
            raise Mismatch("mutation survived: "+name)
    print("PASS all positive checks and %d expected rejections" % len(controls))
    print("Checks cover algebra and finite witnesses. See proof.md for the theorems.")


if __name__ == "__main__":
    main()
