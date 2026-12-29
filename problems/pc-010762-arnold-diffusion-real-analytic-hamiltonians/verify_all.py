"""Exact algebra and uniform inequality certificates for PC-10762.

Python standard library only. No network, file input, floating point, or workers.
The general existence and necessity theorems are proved in proof.md.
"""
from dataclasses import dataclass, replace
from fractions import Fraction as Q
from itertools import permutations


class Rejected(Exception):
    """A named proof obligation did not hold."""


def require(name, condition):
    if not condition:
        raise Rejected(name)


class Poly:
    """Sparse Q-polynomials with a sorted tuple of indeterminates per monomial."""

    def __init__(self, terms):
        self.terms = {k: Q(v) for k, v in terms.items() if v}

    @staticmethod
    def lift(value):
        if isinstance(value, Poly):
            return value
        if not isinstance(value, (int, Q)):
            raise TypeError("exact scalars only")
        return Poly({(): value})

    def __add__(self, other):
        out = self.terms.copy()
        for k, v in self.lift(other).terms.items():
            out[k] = out.get(k, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = {}
        right = self.lift(other).terms
        for a, c in self.terms.items():
            for b, d in right.items():
                key = tuple(sorted(a + b))
                out[key] = out.get(key, 0) + c * d
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("expected a nonnegative integer power")
        out = self.lift(1)
        for _ in range(n):
            out *= self
        return out

    def diff(self, key):
        out = {}
        for k, c in self.terms.items():
            if key in k:
                i = k.index(key)
                out[k[:i] + k[i + 1:]] = c * k.count(key)
        return Poly(out)

    def sub(self, replacements):
        out = self.lift(0)
        for k, c in self.terms.items():
            term = self.lift(c)
            for key in k:
                term *= replacements.get(key, var(key))
            out += term
        return out


def var(name):
    return Poly({(name,): 1})


def same(name, left, right):
    require(name, not (Poly.lift(left) - right).terms)


def determinant(rows):
    size = len(rows)
    result = Poly.lift(0)
    for p in permutations(range(size)):
        inversions = sum(p[i] > p[j] for j in range(size) for i in range(j))
        term = Poly.lift((-1) ** inversions)
        for i, j in enumerate(p):
            term *= rows[i][j]
        result += term
    return result


def check_curve(z_sign=1, slope=1):
    x, y, z, d, u, b, a = map(var, ("x", "y", "z", "d", "u", "b", "a"))
    coords = ("x", "y", "z")
    h = Q(1, 2) * (y - x**2)**2 + (1 + x) * z + Q(z_sign, 2) * z**2
    matrix = [[h.diff(i).diff(j) for j in coords] for i in coords]
    same("curved determinant", determinant(matrix), -1 - 2 * (y - x**2))
    graph = {"y": slope * x**2, "z": 0}
    for i, expected in zip(coords, (0, 0, 1 + x)):
        same("critical arc", h.diff(i).sub(graph), expected)
    same("constant energy", h.sub(graph), 0)
    same("transverse matrix", matrix[1][1], 1)
    # Energy graph with z=d^2 Z and y=x^2+d u, prior to division by d^2.
    Z = var("Z")
    pulled = h.sub({"z": d**2 * Z, "y": x**2 + d * u})
    same("scaled energy", pulled, d**2 * (Q(1, 2) * u**2 + (1 + x) * Z
                                          + Q(1, 2) * d**2 * Z**2))
    # Coefficients of q dx + b dy = a dx + b d(d u), at fixed d.
    q = a - 2 * x * b
    for coord, expected in (("x", a), ("u", d * b)):
        same("canonical one-form", q * x.diff(coord)
             + b * (x**2 + d * u).diff(coord), expected)


def check_irrational_family(m):
    # For h=P/x the polynomial matrix below equals x^3 times its Hessian.
    names = ["x"] + ["y" + str(i) for i in range(m)] + ["z"]
    x, z = var("x"), var("z")
    alpha = [var("alpha" + str(i)) for i in range(m)]
    P = z + Q(1, 2) * sum((var(names[i + 1]) - alpha[i] * x)**2
                           for i in range(m))
    g = [x * P.diff(i) - x.diff(i) * P for i in names]
    rows = [[x * gi.diff(j) - 2 * x.diff(j) * gi for j in names] for gi in g]
    same("irrational family determinant", determinant(rows), -(x**(2*m + 2)))
    tangent = [x] + [x * ai for ai in alpha] + [P]
    same("tangent energy derivative", sum(a * b for a, b in zip(g, tangent)), 0)
    for gi, row in zip(g, rows):
        same("frequency along ruling", sum(a * b for a, b in zip(row, tangent)),
             -x * gi)


def check_mixed_signature(sign=-1):
    # A noncommuting pair A,D with both elliptic and hyperbolic modes.
    # T=P A P has eigenvectors (3,4),(-4,3) and eigenvalues 4,-9.
    def dot(row, col):
        return sum(a*b for a, b in zip(row, col))

    def mul(left, right):
        return tuple(tuple(dot(row, col) for col in zip(*right)) for row in left)

    def act(matrix, vector):
        return tuple(dot(row, vector) for row in matrix)

    P = ((2, 1), (1, 2))
    inv = ((Q(2, 3), Q(-1, 3)), (Q(-1, 3), Q(2, 3)))
    D = mul(P, P)
    T = ((Q(-108, 25), Q(156, 25)), (Q(156, 25), Q(-17, 25)))
    A = mul(inv, mul(T, inv))
    require("noncommuting mixed example", mul(A, D) != mul(D, A))
    require("mixed congruence", mul(P, mul(A, P)) == T)
    ec, eh = (3, 4), (-4, 3)
    require("elliptic eigenvector", act(T, ec) == (12, 16))
    require("hyperbolic eigenvector", act(T, eh) == (36, -27))

    def components(rb, ru):
        B, Y = act(P, rb), act(inv, ru)
        c1, c2 = dot(ec, B), 2*dot(ec, Y)
        plus = 3*dot(eh, Y) + sign*dot(eh, B)
        minus = 3*dot(eh, Y) + dot(eh, B)
        return c1, c2, plus, minus

    rb = (var("b1"), var("b2"))
    ru = (var("u1"), var("u2"))
    c1, c2, plus, minus = components(rb, ru)
    velocity = components(act(A, ru), tuple(-v for v in act(D, rb)))
    for actual, expected in zip(velocity, (2*c2, -2*c1, 3*plus, -3*minus)):
        same("mixed block dynamics", actual, expected)


def check_correction(sign=1):
    # Multiply the transverse contribution to Q' by P*(1+x).
    d, u, P, w, vb, ry, R, R0, avg = map(
        var, ("d", "u", "P", "one_plus_x", "V_b", "r_y", "R", "R0", "avg"))
    lb = vb + avg
    actual = d * w * (lb * (u + d * ry) - u * (vb + R))
    actual -= sign * d * P * u * (avg - R0)
    bounded = d * (w * (d * lb * ry + u * (R0 - R)) + u * (avg - R0) * (w - P))
    same("primitive cancellation", actual, bounded)


@dataclass(frozen=True)
class Bounds:
    radius: Q = Q(1, 10**6)
    jet: Q = Q(1, 10**4)
    eps: Q = Q(1, 10**4)
    delta: Q = Q(1, 100)
    Z: Q = Q(4)
    X: Q = Q(1, 64)
    A: Q = Q(1, 64)
    B: Q = Q(1, 16)
    U: Q = Q(1, 4)
    pl: Q = Q(19, 20)
    ph: Q = Q(21, 20)
    lower_speed: Q = Q(1, 2)
    primitive: Q = Q(1, 100)
    variation: Q = Q(20)
    tau: Q = Q(1, 1024)
    drift: Q = Q(1, 2048)
    time_factor: Q = Q(24, 1024)


def certificate(c):
    """All quantities are exact upper or lower bounds on the entire box."""
    require("positive rational inputs",
            all(isinstance(v, Q) and v > 0 for v in vars(c).values()))
    j, d, Z = c.jet, c.delta, c.Z
    X, A, B, U = c.X, c.A, c.B, c.U
    pl, ph = c.pl, c.ph
    domain = Q(1, 8)
    require("Hessian sign", 2 * (domain + domain**2) < 1)
    # Elementary 6 < 2*pi < 8 and exp(pi/2) < exp(2) < 9.
    require("normalization", 2 - c.radius > 1 and
            1 + 9 + Q(9, 6) + c.radius < 12)
    require("amplitude range", c.eps <= d**2)
    require("Cauchy jets", 2 * 5**2 * c.radius <= j)
    require("action box", max(X, X**2 + d*U, Z*d**2) < domain)
    require("clock denominator", 0 < pl <= 1 - X - d**2 * (Z+j)
            and 1 + X + d**2 * (Z+j) <= ph)
    energy_gap = (1-X)*Z - (U**2/2 + Q(1, 6) + 2 + j + Z**2*d**2/2)
    require("energy bracket", energy_gap > 0)
    # Bounds from (14), after dividing slow speeds by d^2 and fast by d.
    # Here d denotes an upper bound on delta, including the limit at zero.
    qmax = A + 2*X*B
    min_x = (1 - (8*qmax)**2/2 - j) / ph
    require("positive x speed", min_x >= c.lower_speed)
    scale_s = 1 + 2*X + 2*B
    rstar = (1 + 2*X)*j
    require("x speed cap", (1+j)/pl <= 2)
    require("a speed cap", (Z + 2*B + scale_s*j)/pl <= 5)
    require("b speed cap", (U + d*j)/pl <= 1)
    require("u speed cap", (2*X + 8 + rstar)/pl <= 9)
    require("slow energy gradient", 2*B + scale_s*j <= 1 and 2+j <= 3)
    require("fast energy gradient", 2*X + 8 + rstar <= 9)
    # Bounds for J and J_x,J_a,J_b,J_u via a single period of D.
    h = 1 - X
    r0x = rstar * scale_s + 2*j
    r0a = rstar
    r0b = rstar * (1 + 2*X)
    J0 = 2*U*rstar/h
    Jx = 2*U*r0x/h + J0/h
    Ja = 2*U*r0a/h
    Jb = 2*U*r0b/h
    Ju = 2*rstar/h
    require("primitive bounds", max(J0, Jx, Ja, Jb, Ju) <= c.primitive)
    # Mean-value bounds for R-R0 per delta, P-(1+x) per delta^2.
    Rdiff = rstar * (U + Z*d)
    Pdiff = Z + j
    error = (9*j + U*Rdiff)/pl + 2*U*rstar*d*Pdiff/(pl*h)
    variation = 2 + 3*5 + error + (7*d + 10)*c.primitive
    require("energy variation", variation < c.variation)
    require("slow faces", 2*c.tau < X and 5*c.tau < A)
    require("sine barrier domain", B <= Q(1, 2))
    face = min(U**2/2, 8*B**2) - 2*X*B - j - d*c.primitive
    end = j + c.variation*c.tau
    require("fast faces", end < face)
    require("displacement", c.lower_speed*c.tau >= c.drift)
    require("physical time", 12*c.tau/pl <= c.time_factor)
    return energy_gap, min_x, variation, face, end


def main():
    check_curve()
    for m in (1, 2):
        check_irrational_family(m)
    check_correction()
    check_mixed_signature()
    print("PC-10762 | exact finite certificate")
    print("PASS curved model: Hessian, arc, energy scaling, canonical shear")
    print("PASS ruled model: Hessian and frequency identities in n=3,4")
    print("PASS mixed signature: noncommuting transverse forms, center and saddle blocks")
    print("PASS corrected transverse energy: polynomial cancellation")
    c = Bounds()
    gap, speed, variation, face, end = certificate(c)
    print("PASS uniform analytic ball of radius", c.radius, "before normalization")
    print("PASS scaled energy bracket margin >=", gap)
    print("PASS x'/delta^2 >=", speed, ">=", c.lower_speed)
    print("PASS |Q'|/delta^2 <=", variation, "<", c.variation)
    print("PASS Q along passage <=", end, "<", face, "<= Q on fast faces")
    print("PASS epsilon <=", c.eps, "| drift >=", c.drift, "| epsilon*T <=", c.time_factor)
    controls = [
        ("flip z curvature", "curved determinant", lambda: check_curve(z_sign=-1)),
        ("move critical arc", "critical arc", lambda: check_curve(slope=2)),
        ("exchange unstable sign", "mixed block dynamics", lambda: check_mixed_signature(1)),
        ("reverse primitive", "primitive cancellation", lambda: check_correction(-1)),
    ]
    mutations = [
        ("enlarge profile ball", "Cauchy jets", {"radius": Q(1, 1000)}),
        ("raise amplitude", "amplitude range", {"eps": Q(1, 1000)}),
        ("shrink energy bracket", "energy bracket", {"Z": Q(2)}),
        ("overstate speed", "positive x speed", {"lower_speed": Q(1)}),
        ("understate primitive", "primitive bounds", {"primitive": Q(1, 10**5)}),
        ("understate variation", "energy variation", {"variation": Q(17)}),
        ("double passage time", "fast faces", {"tau": Q(1, 512)}),
        ("double displacement", "displacement", {"drift": Q(1, 1024)}),
        ("tighten physical time", "physical time", {"time_factor": Q(1, 1024)}),
    ]
    for label, expected, changes in mutations:
        controls.append((label, expected,
                         lambda changes=changes: certificate(replace(c, **changes))))
    for label, expected, run in controls:
        try:
            run()
        except Rejected as failure:
            if str(failure) != expected:
                raise RuntimeError("wrong rejection for " + label) from failure
            print("REJECT", label, "|", expected)
        else:
            raise RuntimeError("negative control accepted: " + label)
    print("PASS", len(controls), "of", len(controls), "negative controls rejected as specified")
    print("PASS all finite checks. General analytic arguments require proof review.")


if __name__ == "__main__":
    main()
