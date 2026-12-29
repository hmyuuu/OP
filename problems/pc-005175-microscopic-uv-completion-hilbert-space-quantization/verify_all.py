#!/usr/bin/env python3
"""PC-005175. Offline algebra checks for proof.md. Python standard library only.

The symbolic computations use sparse polynomials with exact rational
coefficients. The finite tests supplement the algebra. They do not replace
the analytic arguments about operators, local equations, or group actions.
"""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial, prod


class Failed(Exception):
    """A failed mathematical condition, identified independently of call sites."""


def require(condition, key):
    if not condition:
        raise Failed(key)


class Poly:
    """Small polynomial ring. Sorted tuples of letters denote monomials."""

    def __init__(self, terms):
        self.terms = {m: c for m, c in terms.items() if c}

    @staticmethod
    def lift(a):
        if isinstance(a, Poly):
            return a
        if not isinstance(a, (int, F)):
            raise TypeError("only integers and rationals can be lifted")
        return Poly({(): a})

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __add__(self, other):
        out = self.terms.copy()
        for k, c in Poly.lift(other).terms.items():
            out[k] = out.get(k, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-Poly.lift(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = Poly.lift(other)
        out = {}
        for a, v in self.terms.items():
            for b, w in other.terms.items():
                key = tuple(sorted(a + b))
                out[key] = out.get(key, 0) + v*w
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("natural exponent required")
        return prod([self] * n, start=Poly.lift(1))

    def __eq__(self, other):
        return self.terms == Poly.lift(other).terms


def symbols(names):
    return tuple(Poly({(c,): 1}) for c in names)


def local_action(trace=1, potential=2, curvature=1):
    # Dimensionless z = Box / M^2 and x = H^2 / M^2. Integrate the
    # Hessian square using Ric/M^2 = d x g, before expanding the action.
    d, z, x, lam, f = symbols("dzxlf")
    D = d + 1
    L = z + D*x
    pp = z*z + curvature*d*x*z + 2*x*z + D*x*x
    q = trace*L*L - pp
    require(q == d*x*L, "angular second order")
    # e^(4 chi), e^(2 chi) coefficients from their Taylor series.
    v2 = lam - D*x
    linear = 2*D*x + 2*v2 - F(1, 2)*4*lam
    quadratic = q + 2*4*L + potential*v2 - F(1, 2)*8*lam
    require(linear == 0, "radial stationary")
    require(quadratic == (d*x+8)*z - 2*lam + 6*D*x + d*D*x*x,
            "radial Hessian")
    # Clear D in the trace-free principal polynomial, f denotes F''.
    norm_xi, = symbols("q")
    fourth = d*f*norm_xi**2 - 2*(D*norm_xi**2 - norm_xi**2)
    require(fourth == d*(f-2)*norm_xi**2, "fourth order")
    # A concrete point in (7), M=v=1, D=4, e=1/100.
    D, H, lam, e = 4, F(1, 100), F(1, 100), F(1, 1000)
    x, d = H**2, D-1
    mrad2 = (2*lam-6*D*x-d*D*x*x)/(d*x+8)
    require(lam > D*x and 0 < x < mrad2 < 1, "radial example")
    require(0 < 2*e*e/x < (F(d, 2)-1)**2, "complementary example")


def gauge_mass(sign=1):
    # Check the tensor and phase Hessian on arbitrary formal jets.
    a, b, e, h, H2, phase = symbols("abehxt")
    before = a + H2*phase - e*h
    after = (a+e*b) + H2*(phase+e) - e*(h+b+sign*H2)
    require(before == after, "gauge jet")
    # Independently contract a non-diagonal symmetric tensor with the
    # Lorentzian metric. Check unitary gauge and the lift difference.
    for D in range(3, 9):
        sig = (-1,) + (1,)*(D-1)
        def tensor(t):
            return [[(i+j+2)**2 + (sig[i]*t if i == j else 0)
                     for j in range(D)] for i in range(D)]
        def trace(y):
            return sum(sig[i]*y[i][i] for i in range(D))
        def square(y):
            return sum(sig[i]*sig[j]*y[i][j]**2
                       for i in range(D) for j in range(D))
        def Q(y):
            return trace(y)**2-square(y)
        t, = symbols("t")
        y = tensor(0)
        require(Q(tensor(t))-Q(y) == 2*t*(D-1)*trace(y)+D*(D-1)*t*t,
                "metric direction")
        pure = [[-e*v for v in row] for row in y]
        require(Q(pure) == -e**2*(square(y)-trace(y)**2), "FP sign")
        trfree = [[y[i][j] - (F(sig[i]*trace(y), D) if i == j else 0)
                   for j in range(D)] for i in range(D)]
        require(trace(trfree) == 0 and
                F(D-1, D)*trace(y)**2-square(trfree) == Q(y),
                "compact trace split")


def jet_algebra(broken=False):
    # Finite model for analytic splitting. N shifts the jet order down.
    # On a weight-q monomial divide the infinitesimal action by i.
    # Then (q+N)^(-1) is a finite sum for q != 0.
    basis = tuple(product(range(4), repeat=3))
    for q in (-3, -1, 1, 2):
        def lower(v):
            out = {}
            for mon, coeff in v.items():
                for i, j in enumerate(mon):
                    if j:
                        a = mon[:i] + (j-1,) + mon[i+1:]
                        out[a] = out.get(a, 0) + (i+1)*j*coeff
            return out
        for mon in basis:
            y = {mon: F(1)}
            sol = {}
            for power in range(1+sum(mon)):
                for a, v in y.items():
                    sol[a] = sol.get(a, 0) + v*F((-1)**power, q**(power+1))
                y = lower(y)
            require(not y, "jet nilpotence")
            res = lower(sol)
            for a, v in sol.items():
                res[a] = res.get(a, 0) + (q+int(broken))*v
            require({k: v for k, v in res.items() if v} == {mon: 1},
                    "nilpotent inverse")

    # Independent multiaffine Hessian example. Check interpolation on
    # non-coordinate rank-one lines and on a signed metric decomposition.
    D = 4
    def det(mat):
        out = 0
        for p in permutations(range(D)):
            inv = sum(p[i] > p[j] for i in range(D) for j in range(i+1, D))
            out += (-1)**inv * prod(mat[i][p[i]] for i in range(D))
        return out
    base = [[(i+1)*(j+1)+int(i == j)*(i+2) for j in range(D)]
            for i in range(D)]
    for xi in ((1, 2, -1, 3), (2, 0, 1, -1)):
        def line(t):
            return det([[base[i][j]+t*xi[i]*xi[j] for j in range(D)]
                        for i in range(D)])
        for t in range(-4, 5):
            require(line(t) == (1-t)*line(0)+t*line(1), "rank one")
    def diagonal(v):
        return det([[base[i][j]+int(i == j)*v[i] for j in range(D)]
                    for i in range(D)])
    for t in range(-4, 5):
        v = [-t, t, t, t]
        interp = sum(diagonal(c)*prod(x if b else 1-x for x, b in zip(v, c))
                     for c in product((0, 1), repeat=D))
        require(interp == diagonal(v), "multiaffine")


def edge_algebra(vertical=0, spin=0, sign=1):
    d, s, l, b, u, a = symbols("dslbua")
    r = F(1, 2)*d-1
    delta = F(1, 2)*d-u
    mass = (delta+s-2)*(d-delta+s-2)
    require(mass-(s-1)*(s+d-3+spin) == r*r-u*u, "mass gap")
    def cas(i, j):
        return i*(i+d-1) + j*(j+d-3)
    for k, j, gap in ((l+1, b, l+d*F(1, 2)),
                      (l, b+1, b+r+vertical)):
        require(cas(k, j)-cas(l, b) == 2*gap, "Casimir gap")
    # Ratio (a+u)/(a-u) for an increasing edge. Polynomial identities
    # after clearing the denominator in skewness and coefficient square.
    require((a+u)*(u-a) + sign*(a-u)*(u+a) == 0, "weighted skew")
    require((a+u)*(u-a)**2 == (a-u)*(a*a-r*r+(r*r-u*u)), "unitary block")
    require((r-u)*(r+u) == mass-(s-1)*(s+d-3), "critical weight")
    # Derive the telescoping factors of (17) directly from lambda_l.
    require(l*(l+d-1)-b*(b+d-1) == (l-b)*(l+d-1+b), "Laplacian factors")
    top = l + F(1, 2)*d + r
    bottom = l + F(1, 2)*d - r
    require(top*(l+1)*(l+d+s-1)*(l-s+1)
            == bottom*(l-s+1)*(l+d-1)*(l+d+s-1), "endpoint ratio")


def moment_algebra(denom=0):
    d, l, b, s, X = symbols("dlbsX")
    L = l*(l+d-1)
    S = s*(s+d-2)
    def cost(y):
        return (l-y)*(l+d-1+y)
    require(cost(X) == L-(d-1)*X-X**2, "moment polynomial")
    require(cost(l) == 0 and cost(1-d-l) == 0, "horizontal cancellation")
    require(cost(-1) == (l+1)*(l+d-2+denom), "crossing denominator")
    require((s+1)*S == s*((s+1)*(s+d-2+denom)), "bottom")
    # With l=s+n, s=b+1+k on upward edges or b+k on downward
    # edges, every coefficient of both factors is nonnegative.
    k, n, q = symbols("knq")
    for y, ell in ((b-1, b+1+k+n), (-b-q-1, b+k+n)):
        for v in (ell-y, ell+2+q+y):
            require(all(c >= 0 for c in v.terms.values()) and
                    v.terms.get((), 0) > 0 and v.terms.get(("n",), 0) == 1,
                    "vertical decay")


def bochner(trace_shift=0):
    # (28) gives a second, scalar-only route to (21). Set A = d*h and
    # B = 4*d*R. Every symbolic identity below is denominator-cleared.
    d, l = symbols("dl")
    def eigen(i):
        return i*(i+d-1)

    def A(i):
        z = eigen(i)
        return (d-1)*z*(z-d)

    def B(i, j):
        u, v = eigen(i), eigen(j)
        return d*(u+v-d)*(u+v-d-2*(d-1)) - (4+trace_shift)*u*v

    for i in (2, l):
        # Scalar probabilities have denominator 2*i+d-1.
        num, den = 0, 1
        for m, weight in ((i+1, i+d-1), (i-1, i)):
            if m == 1:
                require(A(m) == 0 and B(i, m) == 0, "missing harmonic")
                continue
            a = weight*B(i, m)**2
            b = (2*i+d-1)*16*A(i)*A(m)
            num, den = num*b + den*a, den*b
        require(den != 0 and (den-num)*(i+1)*(i+d-2) == 2*d*den,
                "Bochner projection")


def mode_grid(norm_shift=0):
    count = 0
    for d in range(3, 10):
        r = F(d, 2)-1
        for s in range(2, 7):
            def h(l):
                # h_l up to a degree-independent positive constant.
                return prod(l*(l+d-1)-k*(k+d-1) for k in range(s))

            def N(l):
                return F(factorial(l+d+s-2+norm_shift), factorial(l-s))

            require(all(h(l) == 0 for l in range(s)), "scalar quotient")
            W0 = F(1)
            for l in range(s, s+32):
                require(W0*h(l)*N(s) == h(s)*N(l), "scalar norm")
                W0 *= F(l+d-1, l+1)

            for ratio in (F(3, 5), F(12, 13), F(99, 101)):
                u = r*ratio
                eta2 = r*r-u*u
                require(eta2 > 0, "open window")
                js = tuple(range(-s if d == 3 else 0, s+1))
                def w(l, j):
                    horiz = prod((k+F(d, 2)+u)/(k+F(d, 2)-u)
                                 for k in range(s, l))
                    vert = (r-u)/(r+u) if j == 0 else prod(
                        (k+r+u)/(k+r-u) for k in range(1, abs(j)))
                    return horiz * vert

                def cas(l, j):
                    return l*(l+d-1)+j*(j+d-3)

                values = {(l, j): w(l, j) for l in range(s, s+9) for j in js}
                for (l, j), wa in values.items():
                    require(wa > 0, "positive norm")
                    for m, k in ((l+1, j), (l, j+1)):
                        if (m, k) not in values:
                            continue
                        wb = values[m, k]
                        delta = F(cas(m, k)-cas(l, j), 2)
                        require(wb*(u-delta) == -wa*(u+delta), "edge skew")
                        coeff2 = wb*(u-delta)**2/wa
                        require(coeff2 == delta**2-r*r+eta2, "edge square")
                        require((coeff2 == eta2) == (m == l and 0 in (k, j)),
                                "only crossing")
                        count += 1
    return count


def dimensions_and_smoothing(offset=0):
    # Orthogonal multiplicity and the harmonic divergence lower bound.
    # n_l >= 2*l^(d-1)/(d-1)! and each denominator factor <= d*l.
    count = 0
    for d in range(3, 11):
        for l in range(2, 67):
            n = comb(l+d, d) - comb(l+d-2, d)
            require(n*factorial(d-1) == (2*l+d-1)*prod(
                l+i for i in range(1, d-1)), "harmonic dimension")
            require(n*factorial(d-1) >= 2*l**(d-1), "rank bound")
            require((l+1)*(l+d-2) <= d*d*l*l, "harmonic tail")
            count += 1
    # Recover (27)'s compressed derivative from a 2 by 2 commutator.
    def mul(a, b):
        return [[sum(a[i][k]*b[k][j] for k in range(2))
                 for j in range(2)] for i in range(2)]
    a, c, x = symbols("acx")
    diag = [[1+a, 0], [0, c]]
    gen = [[0, x], [-x, 0]]
    require(mul(gen, diag)[1][0] - mul(diag, gen)[1][0]
            == -x*(1+offset+a-c), "smoothed multiplier")
    return count


def odd_coefficient(reverse=-1):
    # First jets of the two oriented, normalized expectations in (29).
    # Track the real and imaginary parts of the coefficient from the
    # leading real even constant, with independent input odd derivative.
    q, slope, c, real, imag = symbols("qscab")
    def rotated(orientation, phase_sign):
        return (orientation*real, orientation*imag + phase_sign*q*slope*c)
    p = rotated(1, 1)
    m = rotated(-1, reverse)
    require(p[0]-m[0] == 2*real and p[1]-m[1] == 2*(imag+q*slope*c),
            "odd coefficient")


def negative(label, test, key, **kwargs):
    """Only rejection by the designated equality counts as a detected fault."""
    try:
        test(**kwargs)
    except Failed as failure:
        if failure.args != (key,):
            raise
        print("REJECT", label, "->", key)
        return
    raise Failed("undetected mutation: "+label)


def main():
    print("PC-005175 | exact offline checks")
    local_action()
    gauge_mass()
    print("PASS local action, radial and phase Hessians, gauge and metric directions")
    jet_algebra()
    print("PASS triangular jet example (256 columns), Hessian line interpolation")
    edge_algebra()
    moment_algebra()
    print("PASS mass, Casimir, weighted skewness, boost and moment polynomials")
    bochner()
    print("PASS independent spin-2 Bochner projection (symbolic, including bottom)")
    edges = mode_grid()
    print("PASS scalar quotient, factorial weights and", edges, "rotation edges")
    degrees = dimensions_and_smoothing()
    print("PASS smoothing commutator and", degrees, "dimension/tail cases")
    odd_coefficient()
    print("PASS first odd coefficient under phase rotation")
    controls = [
        ("detune trace square", local_action, "angular second order", dict(trace=2)),
        ("omit Ricci contraction", local_action, "angular second order", dict(curvature=0)),
        ("change radial curvature", local_action, "radial Hessian", dict(potential=3)),
        ("flip metric gauge term", gauge_mass, "gauge jet", dict(sign=-1)),
        ("offset jet weight", jet_algebra, "nilpotent inverse", dict(broken=True)),
        ("shift PM threshold", edge_algebra, "mass gap", dict(spin=1)),
        ("shift vertical Casimir", edge_algebra, "Casimir gap", dict(vertical=1)),
        ("reverse adjoint sign", edge_algebra, "weighted skew", dict(sign=-1)),
        ("shift crossing denominator", moment_algebra, "crossing denominator", dict(denom=1)),
        ("alter trace subtraction", bochner, "missing harmonic", dict(trace_shift=1)),
        ("shift scalar factorial", mode_grid, "scalar norm", dict(norm_shift=1)),
        ("omit projector in smoothing", dimensions_and_smoothing,
         "smoothed multiplier", dict(offset=-1)),
        ("keep reversed phase unchanged", odd_coefficient,
         "odd coefficient", dict(reverse=1)),
    ]
    for label, test, key, kwargs in controls:
        negative(label, test, key, **kwargs)
    print("PASS", len(controls), "of", len(controls), "mutations rejected as expected")
    print("PASS all algebra checks | analytic proofs are in proof.md")


if __name__ == "__main__":
    main()
