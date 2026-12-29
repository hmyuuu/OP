#!/usr/bin/env python3
"""PC-8110. Finite certificates only. Uses no file, randomness or network."""
from fractions import Fraction as Q
from math import factorial

I = range(3)
HALF = Q(1, 2)


class Rejection(Exception):
    pass


def require(ok, name):
    if not ok:
        raise Rejection(name)


# Sparse commutative polynomials over Q. A monomial is a sorted tuple of names.
class Poly:
    def __init__(self, terms):
        self.terms = {k: Q(v) for k, v in terms.items() if v}

    def __add__(self, other):
        data = self.terms.copy()
        for key, val in poly(other).terms.items():
            data[key] = data.get(key, 0) + val
        return Poly(data)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -val for key, val in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        data = {}
        other = poly(other)
        for a, x in self.terms.items():
            for b, y in other.terms.items():
                key = tuple(sorted(a + b))
                data[key] = data.get(key, 0) + x * y
        return Poly(data)

    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("nonnegative integer power required")
        value = poly(1)
        for _ in range(n):
            value *= self
        return value

    def deriv(self, rates):
        result = poly(0)
        for key, val in self.terms.items():
            for j, name in enumerate(key):
                if name in rates:
                    result += Poly({key[:j] + key[j+1:]: val}) * rates[name]
        return result


def poly(x):
    if isinstance(x, Poly):
        return x
    if not isinstance(x, (int, Q)):
        raise TypeError("exact scalar required")
    return Poly({(): x})


def var(name):
    return Poly({(name,): 1})


def vec(name):
    return tuple(var(name + str(i)) for i in I)


def add(x, y):
    return tuple(x[i] + y[i] for i in I)


def sub(x, y):
    return tuple(x[i] - y[i] for i in I)


def scale(a, x):
    return tuple(a * v for v in x)


def dot(x, y):
    return sum(x[i] * y[i] for i in I)


def cross(x, y):
    return tuple(x[(i+1) % 3] * y[(i+2) % 3] -
                 x[(i+2) % 3] * y[(i+1) % 3] for i in I)


def identity(lhs, rhs, name):
    if isinstance(lhs, tuple):
        require(isinstance(rhs, tuple) and len(lhs) == len(rhs), name)
        for u, v in zip(lhs, rhs):
            identity(u, v, name)
    else:
        require(not (poly(lhs) - rhs).terms, name)


def field_from_scalar_gradient(gt, gx, velocity):
    # A = (phi, velocity * phi) for a fixed integrand or endpoint.
    return sub(scale(-1, gx), scale(gt, velocity)), cross(gx, velocity)


def kernels(mutation):
    k, lag, inv, hp = map(var, ("k", "lag", "inv", "hp"))
    n, u, d = vec("n"), vec("u"), vec("d")
    # inv = (1 - n.u)^(-1). Endpoint derivatives of the retarded time.
    h0 = HALF * k**2
    ep = field_from_scalar_gradient(h0 * inv, scale(-h0 * inv, n), u)
    mag = -1 if mutation == "cone-curl" else 1
    identity(ep, (scale(h0 * inv, sub(n, u)),
                  scale(mag * h0 * inv, cross(u, n))), "cone sign")
    # Differentiate the squared interval as a polynomial in lag and d.
    y = lag**2 - dot(d, d)
    gt = hp * y.deriv({"lag": 1})
    gx = tuple(hp * y.deriv({"d" + str(i): 1}) for i in I)
    factor = 1 if mutation == "tail-half" else 2
    identity(field_from_scalar_gradient(gt, gx, u),
             (scale(factor * hp, sub(d, scale(lag, u))),
              scale(factor * hp, cross(u, d))), "tail chain rule")
    # Straight retarded root: (1-u^2)l^2 - 2(u.d)l - d^2 = 0.
    a, b = 1 - dot(u, u), dot(u, d)
    b2 = b**2 + a * dot(d, d)
    root = a * lag**2 - 2 * b * lag - dot(d, d)
    identity((a * lag - b)**2 - b2, a * root, "straight root")
    # Gradient of b^2/2, and its derivative along the translating source.
    grad = tuple(HALF * b2.deriv({"d" + str(i): 1}) for i in I)
    identity(sub(grad, scale(dot(u, grad), u)), scale(a, d), "boost electric")
    identity(cross(scale(-1, grad), u), scale(a, cross(u, d)), "boost magnetic")
    # Differentiate 1 - (1+z)exp(-z) with exp(-z) treated as a jet.
    z, expz = var("z"), var("expz")
    g = 1 - (1 + z) * expz
    identity(g.deriv({"z": 1, "expz": -expz}), z * expz, "Yukawa residual")
    # Odd angular numerator, even squared denominator. No angular averaging
    # assumption on the mollifier other than its even autocorrelation.
    minus = scale(-1, d)
    identity(dot(u, minus)**2 + a * dot(minus, minus), b2, "even denominator")
    identity(add(cross(u, minus), cross(u, d)), (0, 0, 0), "odd numerator")
    # Series coefficient of y^m, with k^(2m+2) removed from h.
    def coeff(m, nu):
        return Q((-1)**m, 2**(2*m+nu) * factorial(m) * factorial(m+nu))

    require(coeff(0, 1) == HALF, "cone coefficient")
    sign = 1 if mutation == "Bessel-sign" else -1
    for m in range(32):
        require(2 * (m + 1) * coeff(m + 1, 1) == sign * coeff(m, 2),
                "Bessel derivative")
        # For derivatives j=1..3 the expression is
        # (-1/2)^j k^(2+2j) J_(1+j)(k sqrt(y))/(k sqrt(y))^(1+j).
        for j in range(1, 4):
            require(Q(factorial(m+j), factorial(m)) * coeff(m+j, 1)
                    == (-HALF)**j * coeff(m, 1+j), "higher kernel jets")
        require(4 * (m + 1) * (m + 2) * coeff(m + 1, 1) + coeff(m, 1) == 0,
                "massive radial equation")
    # General-index cancellation after using factorial ratios and clearing
    # denominators. h solves 4y h'' + 8h' + k^2 h = 0 in the cone.
    m = var("m")
    identity(4 * m * (m + 1) + 8 * (m + 1), 4 * (m + 1) * (m + 2),
             "radial recurrence")
    identity(2 * (m + 1), -sign * (2 * m + 2), "Bessel ratio")


def four_tensor(energy, momentum, stress):
    return ((energy,) + momentum,) + tuple(
        (momentum[i],) + tuple(stress(i, j) for j in I) for i in I)


def maxwell(e, b):
    energy = HALF * (dot(e, e) + dot(b, b))
    return four_tensor(energy, cross(e, b), lambda i, j:
                       int(i == j) * energy - e[i]*e[j] - b[i]*b[j])


def proca(phi, w):
    energy = HALF * (phi**2 + dot(w, w))
    pressure = HALF * (phi**2 - dot(w, w))
    return four_tensor(energy, scale(phi, w), lambda i, j:
                       w[i]*w[j] + int(i == j) * pressure)


def curl(grad):
    # grad[axis][component]
    return tuple(grad[(i+1) % 3][(i+2) % 3] -
                 grad[(i+2) % 3][(i+1) % 3] for i in I)


def trace(grad):
    return sum(grad[i][i] for i in I)


def rates3(name, values):
    return {name + str(i): values[i] for i in I}


def balance(mutation):
    # Generic first jets in Gaussian units, with 4*pi absorbed in the sources
    # and stresses. Only Maxwell, Lorenz and potential-derivative constraints
    # are imposed. G=(D,H) and (Q,C)=F(W), so F=(D-Q,H-C).
    mass, rho, phi = var("k2"), var("rho"), var("phi")
    j, w = vec("j"), vec("w")
    D, H, Qe, C = vec("D"), vec("H"), vec("Q"), vec("C")
    spatial = [{} for _ in I]
    time = {}

    def maxwell_jets(ename, bname, charge, current):
        def constrained_gradient(name, div):
            rows = [vec(name + str(i) + "_") for i in I]
            rows[2] = rows[2][:2] + (div - rows[0][0] - rows[1][1],)
            return rows
        ge = constrained_gradient(ename, charge)
        gb = constrained_gradient(bname, poly(0))
        for i in I:
            spatial[i].update(rates3(ename, ge[i]))
            spatial[i].update(rates3(bname, gb[i]))
        time.update(rates3(ename, sub(curl(gb), current)))
        time.update(rates3(bname, scale(-1, curl(ge))))

    maxwell_jets("D", "H", rho, j)
    direction = 1 if mutation == "KG-current" else -1
    maxwell_jets("Q", "C", rho - mass*phi, add(j, scale(direction*mass, w)))
    gphi = vec("gphi")
    gw = [list(vec("gw" + str(i) + "_")) for i in I]
    for i in I:
        a, b = (i+1) % 3, (i+2) % 3
        gw[a][b] = C[i] + gw[b][a]
    identity(curl(gw), C, "potential curl")
    for i in I:
        spatial[i]["phi"] = gphi[i]
        spatial[i].update(rates3("w", gw[i]))
    time["phi"] = -trace(gw)
    time.update(rates3("w", scale(-1, add(Qe, gphi))))
    E, B = sub(D, Qe), sub(H, C)
    mg, mw, pw = maxwell(D, H), maxwell(Qe, C), proca(phi, w)
    sign = 1 if mutation == "stress-sign" else -1
    tensor = tuple(tuple(mg[i][l] - mw[i][l] + sign*mass*pw[i][l]
                         for l in range(4)) for i in range(4))
    rates = [time] + spatial
    divergence = tuple(sum(row[l].deriv(rates[l]) for l in range(4))
                       for row in tensor)
    force = (dot(E, j),) + add(scale(rho, E), cross(j, B))
    identity(divergence, scale(-1, force), "four-momentum divergence")
    mom = sub(add(cross(D, B), cross(E, H)),
              add(cross(E, B), scale(mass*phi, w)))
    identity(tensor[0][1:], mom, "BLTP momentum density")
    # Polarization via M(G+F) and M(G-F).
    mplus, mf = maxwell(add(D, E), add(H, B)), maxwell(E, B)
    for i in range(4):
        for l in range(4):
            identity(mg[i][l] - mw[i][l],
                     HALF*(mplus[i][l] - mw[i][l]) - mf[i][l],
                     "singular stress cancellation")
    v = vec("v")
    identity(dot(v, add(E, cross(v, B))), dot(v, E), "mechanical power")


def preparation(mutation):
    # Fourier symbols, with the numerator of the initial massive potential
    # divided out. nu = v.xi, om = |xi|^2 + k^2.
    nu, k2, x = var("nu"), var("k2"), var("xi2")
    om = x + k2
    denom = om + (1 if mutation == "boost-sign" else -1)*nu**2
    identity(denom - om, -nu**2, "massive second datum")
    # Common denominator x*(x+k2) for the two retarded resolvents;
    # here x is an abstract wave symbol.
    identity((k2 + x) * ((x + k2) - x), k2 * (x + k2), "vacuum multiplier")
    # Joint scaling powers of N, including the singlet source and force.
    charge = -HALF if mutation != "fixed-charge" else Q(0)
    scaled_field = -HALF
    require(1 + charge + scaled_field == 0 and charge - scaled_field == 0
            and 2*charge == -1 and 2*scaled_field == -1, "charge normalization")
    # Derivative allocation in the H^s commutators.
    for s in (6, 11, 12):
        for k in range(1, s+1):
            l = s+1-k
            if s >= 11:
                require(min(k, l) <= s-4 and max(k, l) <= s, "Sobolev allocation")
            else:
                # At order 6 the transport coefficient has the top bound.
                require(k <= 12-4 and l <= s, "low-order transport")
    require(10 - 1 >= 6 and 6 > 1 + Q(6, 2), "embedding margin")
    # Dv(p) = (I - vv^T)/energy. The inverse matrix has an extra
    # vv^T/(1-v^2) term. Clear the denominator before multiplication.
    v = vec("velocity")
    a = 1 - dot(v, v)
    for i in I:
        for j in I:
            mul = sum((int(i == l) - v[i]*v[l]) *
                      (a*int(l == j) + v[l]*v[j]) for l in I)
            identity(mul, a*int(i == j), "velocity inverse")


def inverse(mutation):
    # g >= max(1, Lip(p(v)), L*(R+1), exp(2*L*R)), R the regular row
    # bound including the time interval. eps >= 1/N bounds a single entry.
    g, eps, a, out = (var(n) for n in ("g", "eps", "a", "output"))
    A = 2*g*a
    B = 2*g*g*eps*A
    diagonal = 1 if mutation == "unweighted-self" else eps
    backward = g*(g*(out + B) + g*B + g*diagonal*A)
    upper = g**2*out + 10*g**5*eps*a
    # Substituting g=1+r, the difference must be coefficientwise nonnegative.
    r = var("r")
    remainder = poly(0)
    for key, coeff in (upper - backward).terms.items():
        term = poly(coeff)
        for symbol in key:
            term *= 1+r if symbol == "g" else var(symbol)
        remainder += term
    require(all(c >= 0 for c in remainder.terms.values()), "inverse absorption")
    identity(upper - backward, 2*(g**5-g**3)*eps*a, "absorption slack")
    # Six-dimensional cube expansion when a <= 2*g^2*output.
    identity((2*g**2)**6, 64*g**12, "inverse volume distortion")


def powers(mutation):
    # A scale with parameter a is N^(-a). Logarithms and exp(C*k^6)
    # may consume an arbitrarily small positive power.
    h, eta = Q(2, 5), Q(9, 20)
    b, d, lam = Q(3, 4), Q(2), Q(1, 10)
    sigma, cell, logk = Q(1, 50), Q(1, 10), Q(1, 8)
    if mutation == "coarse-gap":
        d = Q(3, 2)
    if mutation == "large-near-ball":
        b = Q(1, 2)
    if mutation == "fast-cost":
        lam = Q(1, 4)
    if mutation == "large-kappa":
        logk = Q(1, 6)
    if mutation == "excision":
        sigma = Q(1, 25)
    if mutation == "bootstrap":
        eta = h
    require(6*logk < 1, "subpower growth")
    require(0 < h < b < d and b < 1, "scale order")
    require(3*h > 1 and 1-h > 0 and 1-b > 0, "counts and far rows")
    require(1-2*eta > 0 and 3-h > eta and 1 > eta, "field concentration")
    require(eta-h > 0, "trajectory bootstrap")
    require(6*cell < 1-2*cell and cell < eta, "initial transport coupling")
    require(min(1-b, lam, 1) > 0, "one-source smallness")
    # fast row = O(N^(2h-1)*log^2 N). Markov exponent for the slow
    # rows uses N^2 ordered pairs / N, a 3D inverse-distance integral,
    # and a relative-velocity ball.
    fast_margin = 1 - 2*h - lam
    require(fast_margin > 0, "fast row closure")
    vdim = 0 if mutation == "drop-velocity" else 3
    slow = (3-1)*b + vdim*h - 1 - lam
    gap = 3*d - d - 2
    init = 3*d - 2
    require(gap > Q(3, 2) and init > Q(3, 2), "gap union bound")
    require(slow > Q(3, 2), "slow row summability")
    # Cut away radius N^-sigma in (32), using L^1 for G and L^2 for W.
    g_decay = min(sigma, cell - 3*sigma, cell - 2*sigma, 1)
    w_decay = min(sigma/2, cell - 2*sigma, cell, 1)
    df_decay = min(2*sigma, cell - 2*sigma, cell - sigma, 1)
    require(min(g_decay, w_decay, df_decay) > 0, "field excision")
    return (1-2*eta, eta-h, fast_margin, gap, slow, g_decay, w_decay, df_decay)


SUITE = (
    ("cone, Bessel series, straight field and tail", kernels),
    ("Maxwell and Proca stress, four-divergence and power", balance),
    ("Fourier data, scaling and derivative allocation", preparation),
    ("tagged inverse estimate and volume factor", inverse),
    ("sampling, stops and field exponents", powers),
)

# Each control changes an input to the same checker used on the positive case.
# A different rejection, an unexpected exception or survival fails the run.
CONTROLS = (
    (kernels, "cone-curl", "cone sign"),
    (kernels, "tail-half", "tail chain rule"),
    (kernels, "Bessel-sign", "Bessel derivative"),
    (balance, "KG-current", "four-momentum divergence"),
    (balance, "stress-sign", "four-momentum divergence"),
    (preparation, "boost-sign", "massive second datum"),
    (preparation, "fixed-charge", "charge normalization"),
    (inverse, "unweighted-self", "inverse absorption"),
    (powers, "bootstrap", "trajectory bootstrap"),
    (powers, "coarse-gap", "gap union bound"),
    (powers, "large-near-ball", "slow row summability"),
    (powers, "drop-velocity", "slow row summability"),
    (powers, "fast-cost", "fast row closure"),
    (powers, "large-kappa", "subpower growth"),
    (powers, "excision", "field excision"),
)


def main():
    print("PC-8110 | exact finite checks")
    for name, test in SUITE:
        test(None)
        print("PASS", name)
    labels = ("concentration margin", "bootstrap margin", "fast margin",
              "gap decay", "slow decay", "G decay", "W decay", "field derivative decay")
    values = powers(None)
    require(values == (Q(1, 10), Q(1, 20), Q(1, 10), Q(2), Q(8, 5),
                       Q(1, 50), Q(1, 100), Q(1, 25)), "reported powers")
    for label, value in zip(labels, values):
        print("POWER", label, "=", value)
    for test, mutation, reason in CONTROLS:
        try:
            test(mutation)
        except Rejection as err:
            if str(err) != reason:
                raise
            print("REJECT", mutation, "|", reason)
        else:
            raise RuntimeError("surviving mutation " + mutation)
    print("PASS", len(CONTROLS), "negative controls rejected as intended")
    print("Scope limited to finite identities and inequalities. Analytic proof requires review.")


if __name__ == "__main__":
    main()

