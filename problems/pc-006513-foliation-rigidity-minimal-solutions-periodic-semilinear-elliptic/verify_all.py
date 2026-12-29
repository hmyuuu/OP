"""Exact, offline checks for PC-6513. No external data or third-party packages.

This is an algebra audit. ODE existence, limits, global arguments, and the
infinite Fourier argument are mathematical proofs in the accompanying text.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd


class Failure(Exception):
    """An identity or bound failed its check."""


def require(condition, label):
    if not condition:
        raise Failure(label)


class Poly:
    """Sparse rational polynomial. Monomials are sorted tuples of names."""

    def __init__(self, data):
        if isinstance(data, Poly):
            data = data.d
        elif not isinstance(data, dict):
            data = {(): Q(data)}
        self.d = {m: Q(c) for m, c in data.items() if c}

    def __add__(self, other):
        out = self.d.copy()
        for m, c in Poly(other).d.items():
            out[m] = out.get(m, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.d.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        rhs = Poly(other).d
        for m, c in self.d.items():
            for n, v in rhs.items():
                key = tuple(sorted(m + n))
                out[key] = out.get(key, 0) + c * v
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("nonnegative polynomial exponent required")
        result = Poly(1)
        for _ in range(n):
            result *= self
        return result

    def deriv(self, name):
        out = {}
        for m, c in self.d.items():
            if name in m:
                i = m.index(name)
                out[m[:i] + m[i + 1:]] = m.count(name) * c
        return Poly(out)

    def sub(self, **values):
        out = Poly(0)
        for m, c in self.d.items():
            term = Poly(c)
            for name in m:
                term *= values[name] if name in values else var(name)
            out += term
        return out


def var(name):
    return Poly({(name,): 1})


def variables(names):
    return tuple(var(name) for name in names.split())


def identity(left, right, label):
    require(not (Poly(left) - Poly(right)).d, label)


def potential(mut):
    # C = cos(2 pi s), L = sin(2 pi s), P = pi as a formal constant.
    a, C, L, P = variables("a C L P")
    f = a * (1 - C)
    V = (1 if mut == "potential sign" else -1) * Q(1, 2) * f**2
    force = -(V.deriv("C") * (-2 * P * L))
    identity(force, f * (2 * P * a * L), "negative potential derivative")
    identity(force.sub(C=0, L=1), 2 * P * a**2, "quarter-period force")
    # The lower estimate for T: c^2 + (2 pi^2 a c)^2.
    c = var("c")
    identity(c**2 + (2 * P**2 * a * c)**2, (1 + 4 * P**4 * a**2) * c**2,
             "period lower estimate")


def differential(mut):
    f, g, c, df, dg, E = variables("f g c df dg E")
    # E = e.e. Differentiate the first integral as a polynomial identity.
    integral = g**2 - f**2 - c**2
    derivative = integral.deriv("g") * dg + integral.deriv("f") * df
    laplacian = E * g * dg * (2 if mut == "double Laplacian" else 1)
    identity(laplacian - f * df, (E - 1) * g * dg + Q(1, 2) * derivative,
             "PDE residual")
    identity(integral.sub(g=f, c=0), 0, "stationary branch")
    identity(derivative.sub(g=f, dg=df), 0, "undivided derivative")


def calibration(mut):
    # Formal Gram entries of b, p = grad w, e. No dimension is fixed.
    bb, pp, bp, ep, E, f, g, c = variables("bb pp bp ep E f g c")
    twice_density = bb + 2 * bp + pp + f**2
    twice_square = pp - 2 * ep * g + E * g**2
    flux = (0 if mut == "missing shear" else bp) + ep * g
    constant = bb + (1 if mut == "constant sign" else -1) * c**2
    residual = twice_square + 2 * flux + constant - twice_density
    identity(residual, (E - 1) * g**2 + (g**2 - f**2 - c**2),
             "pointwise square and divergence")
    identity(twice_square.sub(pp=g**2, ep=g, E=1), 0, "leaf saturation")


def flow(mut):
    # y = cot(pi s), z = 1/y, K = 2 pi a. Check both charts.
    y, z, K, t, h, a, P = variables("y z K t h a P")
    # cos(2 pi s) = (y^2 - 1)/(1+y^2). Clear the positive denominator.
    den = 1 + y**2
    numerator = a * (den - (y**2 - 1))
    y_prime = -P * den
    motion = y + (1 if mut == "return sign" else -1) * K * t
    identity(den * motion.deriv("t").sub(K=2*P*a), y_prime * numerator,
             "flow direction")
    identity(motion.sub(y=motion.sub(t=h)), motion.sub(t=t+h), "flow law")
    identity(motion.sub(y=motion.sub(t=-t)), y, "inverse flow")
    denom = 1 - K * t * z
    # The reciprocal chart of the translation y -> y - Kt.
    identity(denom.sub(z=0) + z * motion.sub(y=0), denom,
             "reciprocal chart")
    identity(denom - z * denom.deriv("z"), 1, "positive chart derivative")
    identity(denom - K * h * z, denom.sub(t=t+h), "equilibrium chart law")
    identity(denom.sub(z=0), 1, "equilibrium regularity")
    # At a = 1/(2 pi), one unit of time subtracts exactly one from y.
    identity(motion.sub(t=1, K=1), y-1, "nontrivial holonomy")


def deck(mut):
    # On heights the action is flow by -e.m, then shift by j-b.m.
    # The two operations commute when the shift is integral. Compare
    # total flow time and height shift for arbitrary translation data.
    x, m, n, u, v, j, k, r, T = variables("x m n u v j k r T")
    # x=e.x, m=e.m, n=e.n, u=b.m, v=b.n in this block.
    time = (1 if mut == "deck time sign" else -1) * m
    shift = j - (0 if mut == "lost deck shift" else u)
    identity(x + time, x-m, "translated flow time")
    identity(shift, j-u, "translated height")
    identity(time + time.sub(m=n), time.sub(m=m+n), "time composition")
    identity(shift + shift.sub(j=k, u=v), shift.sub(j=j+k, u=u+v),
             "shift composition")
    # Flow gains one height per period. Check periodic drift subtraction.
    drift = 1 - (2 if mut == "period factor" else 1) * r * T
    identity(drift, -(r*T-1), "periodic drift")


def inverse_map(mut):
    # w(t+p) = -p. In the squared norm change, the extra term must
    # be a full t derivative. For the Taylor-free potential comparison
    # V(t+p) dt = V(y)(1+w_y) dy, integrate the extra term by parts.
    p, pt, w, wy, V, Vy, X, M, q, d = variables("p pt w wy V Vy X M q d")
    correction = (p**2 * (1 + pt)) - p**2
    identity(correction, (Q(1, 3) * p**3).deriv("p") * pt,
             "Jacobian cancellation")
    excess = V * (1 + wy) - V
    boundary = (V*w).deriv("V") * Vy + (V*w).deriv("w") * wy
    bulk = (1 if mut == "parts sign" else -1) * Vy * w
    identity(excess, boundary + bulk, "inverse Jacobian integration by parts")
    # d represents 1/(2 pi), hence S = d^2 M^2.
    bound = q * M * d * X - Q(1, 2) * X**2
    factor = Q(1, 4) if mut == "Fourier factor" else Q(1, 2)
    identity(bound, factor * q**2 * d**2 * M**2 - Q(1, 2)*(X - q*d*M)**2,
             "Fourier square completion")


def denominator(k, ell, mut):
    if mut == "unreduced period":
        return abs(ell)
    return abs(ell) // gcd(abs(ell), *k)


def resonances(mut):
    # Test the gcd formula against actual first returns, independent of gcd.
    # Also test the normalized spatial average by integer frequency indices
    # on [0,q]^n, after substituting an arbitrary second height frequency.
    count = 0
    for k in product(range(-2, 3), repeat=2):
        for ell in range(-6, 7):
            if not ell:
                continue
            alpha = tuple(Q(-ki, ell) for ki in k)
            q = denominator(k, ell, mut)
            first = next(t for t in range(1, abs(ell)+1)
                         if all((t*a).denominator == 1 for a in alpha))
            require(q == first, "least denominator")
            winds = tuple(int(q*a) for a in alpha)
            for l in range(-3, 4):
                for h in product(range(-1, 2), repeat=2):
                    sign = -1 if mut == "resonance sign" else 1
                    survives = all(q*j + sign*l*w == 0
                                   for j, w in zip(h, winds))
                    expected = all(ell*j == l*i for j, i in zip(h, k))
                    require(survives == expected, "resonant character selection")
                    count += 1
    return count


def spectrum(mut):
    # Convolve the Laurent polynomial f = 1-(Z+Z^-1)/2 with itself.
    f = {-1: Q(-1, 2), 0: Q(1), 1: Q(-1, 2)}
    V = {}
    for i, x in f.items():
        for j, y in f.items():
            V[i+j] = V.get(i+j, 0) - x*y/2
    expected = {-2: Q(-1, 8), -1: Q(1, 2), 0: Q(-3, 4),
                1: Q(1, 2), 2: Q(-1, 8)}
    require(V == expected, "potential Fourier coefficients")
    B, S = Q(0), Q(0)
    for ell, v in V.items():
        if ell:
            q = denominator((-ell, -ell), ell, "")
            B += ell**2 * q**2 * abs(v)
            S += (abs(ell) if mut == "Parseval weight" else ell**2) * v**2
    require(B == 2 and S == Q(5, 8), "threshold example")
    require(abs(V[1]) > S/2, "first harmonic obstruction")
    return B, S


def main():
    checks = (potential, differential, calibration, flow, deck, inverse_map)
    print("PC-6513 | exact algebra audit")
    for check in checks:
        check("")
        print("PASS", check.__name__)
    count = resonances("")
    print("PASS resonances | 300 denominators |", count, "character tests")
    B, S = spectrum("")
    print("PASS spectrum | B =", B, "| S =", S, "| S/2 =", S/2)

    # A mutation counts only when the intended identity itself rejects it.
    controls = (
        (potential, "potential sign", "negative potential derivative"),
        (differential, "double Laplacian", "PDE residual"),
        (calibration, "missing shear", "pointwise square and divergence"),
        (calibration, "constant sign", "pointwise square and divergence"),
        (flow, "return sign", "flow direction"),
        (deck, "deck time sign", "translated flow time"),
        (deck, "lost deck shift", "translated height"),
        (deck, "period factor", "periodic drift"),
        (inverse_map, "parts sign", "inverse Jacobian integration by parts"),
        (inverse_map, "Fourier factor", "Fourier square completion"),
        (resonances, "unreduced period", "least denominator"),
        (resonances, "resonance sign", "resonant character selection"),
        (spectrum, "Parseval weight", "threshold example"),
    )
    for check, mutation, label in controls:
        try:
            check(mutation)
        except Failure as exc:
            require(str(exc) == label, "unexpected failure for " + mutation)
            print("REJECT", mutation, "|", label)
        else:
            raise Failure("undetected mutation " + mutation)
    print("PASS |", len(controls), "of", len(controls), "negative controls rejected")
    print("Scope: exact identities and finite checks. See proof.md for analysis.")


if __name__ == "__main__":
    main()
