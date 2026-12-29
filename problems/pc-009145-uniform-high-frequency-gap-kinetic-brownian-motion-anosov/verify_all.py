"""PC-9145. Exact finite checks accompanying proof.md.

No numerical spectral extrapolation. No file reads, randomness or network.
Each mutation changes an input to a positive check. A mutation is accepted
as a negative control only when it triggers the intended failed identity.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


class Mismatch(Exception):
    pass


def check(name, condition):
    if not condition:
        raise Mismatch(name)


# Free polynomial algebra. A term carries a noncommutative word, a sorted
# commutative word of scalar indeterminates, i to power 0 or 1, and a rational.
class Poly:
    def __init__(self, terms):
        self.terms = {k: Q(v) for k, v in terms.items() if v}

    @staticmethod
    def cast(x):
        return x if isinstance(x, Poly) else Poly({("", "", 0): Q(x)})

    def __add__(self, other):
        out = self.terms.copy()
        for key, c in self.cast(other).terms.items():
            out[key] = out.get(key, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __rsub__(self, other):
        return self.cast(other) + (-self)

    def __mul__(self, other):
        out = {}
        for (w, s, i), a in self.terms.items():
            for (u, t, j), b in self.cast(other).terms.items():
                key = (w + u, "".join(sorted(s + t)), (i + j) % 2)
                out[key] = out.get(key, 0) + (-1 if i + j == 2 else 1) * a * b
        return Poly(out)

    __rmul__ = __mul__

    def __eq__(self, other):
        return self.terms == self.cast(other).terms

    def adj(self):
        # All named generators are self-adjoint. Reverse products.
        return Poly({(w[::-1], s, i): (-1)**i * c
                     for (w, s, i), c in self.terms.items()})


def op(name):
    return Poly({(name, "", 0): 1})


def scalar(name):
    return Poly({("", name, 0): 1})


I = Poly({("", "", 1): 1})
half = Q(1, 2)


def comm(a, b):
    return a*b - b*a


def anti(a, b):
    return a*b + b*a


def energy(mutation):
    H, P, B, C = map(op, "HPBC")
    h, mu, beta, s = map(scalar, "hmbs")
    X = I*H
    residual = X + mu*P*P - beta - I*s
    # The two sides are generated from the residual and the claimed formulas.
    sign = -1 if mutation == "drift" else 1
    re = -(B*residual + residual.adj()*B)
    check("real identity", re == sign*comm(X, B) + 2*beta*B - mu*anti(P*P, B))
    sign = -1 if mutation == "imaginary" else 1
    im = -I*half*h*(C*residual - residual.adj()*C)
    check("imaginary identity",
          im == half*anti(h*(H-s), C) - sign*I*half*h*mu*comm(C, P*P))
    factor = 1 if mutation == "square" else 2
    check("dissipative square", anti(P*P, B) == factor*P*B*P + comm(P, comm(P, B)))
    # Polarized real identity behind (7), tested in the full free algebra.
    U, V = op("U"), op("V")
    cross = V*residual*U + U*residual*V
    check("mixed derivatives", cross + cross.adj() ==
          2*mu*(V*P*P*U + U*P*P*V) - 2*beta*anti(V, U))


def frame(mutation):
    # H -> ad_V(H) on horizontal indices. Check the bracket action,
    # the orthogonal Lie bracket and the quadratic Casimir in degree two.
    total = 0
    for d in range(2, 7):
        basis = tuple(range(d))
        rot = [(i, j) for i in basis for j in basis if i < j]
        def apply(pair, k):
            i, j = pair
            if k == i:
                return 1, j
            if k == j:
                return (-1 if mutation != "rotation" else 1), i
            return 0, k

        for j in range(1, d):
            check("rotation signs", apply((0, j), 0) == (1, j)
                  and apply((0, j), j) == (-1, 0))
        # For each generator G, [G,V_a] = sum_b c_ab V_b. Skew c
        # annihilates sum_ab c_ab (V_b V_a + V_a V_b) as a free polynomial.
        for g in rot:
            terms = {}
            for a in rot:
                def bracket_entry(i, j):
                    f, k = apply(a, i)
                    h, l = apply(g, k)
                    r, m = apply(g, i)
                    u, v = apply(a, m)
                    return f*h*(l == j) - r*u*(v == j)
                for b in rot:
                    coeff = bracket_entry(*b)
                    for pair in [(a, b), (b, a)]:
                        terms[pair] = terms.get(pair, 0) + coeff
                    total += 1
            check("Casimir", not any(terms.values()))
    return total


def exponents(mutation):
    # Upper bounds in powers of epsilon and (1+y). Nonnegative epsilon
    # exponent means uniform for bounded noise. In (4),(6),(7), y=sqrt(e)Y.
    scale = {"U": (-half, 0), "Y": (-half, 1), "T": (-1, 1),
             "P": (-1, 1 if mutation == "bootstrap" else half), "Z": (-1, 1)}
    # Each pair gives an epsilon multiplier and the factors of the monomial.
    def bound(terms, y_order, name):
        for eps, factors in terms:
            e = eps + sum(scale[f][0] for f in factors)
            power = sum(scale[f][1] for f in factors)
            check(name, e >= 0 and power <= y_order)
    bound([(1, ""), (1, "UU"), (1, "UY")], 1, "vertical estimate")
    bound([(1, ""), (1, "YY"), (1, "UY"), (2, "TT")], 2, "horizontal estimate")
    bound([(1, ""), (1, "UU"), (1, "Y"), (1, "UY"), (2, "PZ")]
          + [(2, x+y) for x in "YT" for y in "PU"], Q(3, 2), "subquadratic bound")
    # mu*(h+1/r)^2 and h*mu*(h+1/r) split as epsilon plus negative order.
    h, v, mu = map(scalar, "hvm")
    check("noise scale", mu*(h+v)*(h+v) == mu*h*h + mu*v*(2*h+v))
    check("central correction", h*mu*(h+v) == mu*h*h + mu*h*v)
    # In the adapted norm the derivative of p=plus/(plus+minus) is
    # strictly positive on mixed directions. Denominator cleared.
    a, b, c, d = map(scalar, "abcd")  # f_+, f_-, Hf_+, -Hf_-
    numer = c*(a+b) - a*(c-d)
    check("cone ratio", numer == c*b + a*d and all(v > 0 for v in numer.terms.values()))


def weyl(mutation):
    # Symbolic phases of e^(i(a x + b D)), D=-i d/dx.
    a, b, c, d, x = map(scalar, "abcdx")
    k = 1 if mutation == "midpoint" else half
    def phase(a, b, y):
        return a*(y+k*b)
    cocycle = phase(a,b,x) + phase(c,d,x+b) - phase(a+c,b+d,x)
    check("Weyl midpoint", cocycle == -half*(a*d-b*c))
    # Independent magnetic kernel calculation. alpha=(-v du+u dv)/2.
    u, v = map(scalar, "uv")
    def magnetic(u, v, a, b):
        return half*((v+half*b)*a-(u+half*a)*b)
    defect = magnetic(u,v,a,b) + magnetic(u+a,v+b,c,d) - magnetic(u,v,a+c,b+d)
    check("contact sign", defect == cocycle)
    e, f = map(scalar, "ef")
    def twist(u,v,w,z):
        return -half*(u*z-v*w)
    check("associative phase", twist(a,b,c,d)+twist(a+c,b+d,e,f)
          == twist(c,d,e,f)+twist(a,b,c+e,d+f))


def heat(mutation):
    # Exact Gaussian moment expansion of the two-sided average (32).
    # Left and right powers are kept separate even though both use P.
    def moment(k):
        if k % 2:
            return Q(0)
        variance = 1 if mutation == "variance" else 2
        return Q(factorial(k)*variance**(k//2), 2**(k//2)*factorial(k//2))
    P, A = op("P"), op("A")
    powers = [Poly.cast(1)]
    for _ in range(12):
        powers.append(powers[-1]*P)
    direct = A
    for j in range(7):
        averaged = Poly.cast(0)
        for l in range(2*j+1):
            r = 2*j-l
            coeff = moment(l)*moment(r)
            if mutation == "shared":
                # One random unitary and its adjoint instead of two averages.
                coeff = (-1)**r*moment(l+r)
            averaged += ((-1)**j*coeff/Q(factorial(l)*factorial(r))
                         * powers[l]*A*powers[r])
        check("heat anticommutator", averaged == direct)
        direct = -Q(1, j+1)*anti(P*P, direct)
    # First-order split identity in the noncommuting transport/heat letters.
    T, D = op("T"), op("D")
    check("split step", (1+T)*(1-D) + T*D == 1 + T - D)



def squeeze(mutation):
    # Arbitrary symbolic 2x2 A. Denominators are cleared by det A.
    a,b,c,d = map(scalar, "abcd")
    A = ((a,b),(c,d))
    det = a*d-b*c
    dual = ((d,-c),(-b,a))
    if mutation == "transpose":
        dual = ((d,-b),(-c,a))
    def apply(M, z):
        return tuple(sum(x*y for x,y in zip(row,z)) for row in M)
    def pair(z, w):
        return sum(x*y for x,y in zip(z,w))
    y = tuple(map(scalar, "uv"))
    p = tuple(map(scalar, "pq"))
    check("dual block", pair(apply(A,y), apply(dual,p)) == det*pair(y,p))
    # The inverse change of Fourier variable is eta=A^T theta.
    jac = dual[0][0]*dual[1][1]-dual[0][1]*dual[1][0]
    check("dual Jacobian", jac == det)
    # Exact check in every principal direction for rational singular values.
    # Squared overlap with the normalized Gaussian at zero equals
    # product 2*sigma/(1+sigma^2), bounded by 2^n times |det A|.
    count = 0
    for n in range(1, 6):
        for sigmas in product((Q(1,2), Q(2,3), Q(5,9)), repeat=n):
            jacobian = Q(1)
            overlap2 = Q(1)
            for s in sigmas:
                jacobian *= s
                overlap2 *= 2*s/(1+s*s)
            vector_factor2 = 1 if mutation == "determinant" else jacobian
            check("half density", vector_factor2/jacobian == 1)
            check("packet bound", overlap2 <= 2**n*jacobian)
            count += 1
    return count


def covariance(mutation):
    # Use e^(-kappa*tau) <= r = 1/(1+kappa*tau). For the envelope
    # tau*sum_(j>=1) r^(2j) <= 1/(2*kappa) check the polynomial slack.
    k, t = map(scalar, "kt")
    slack = (1+k*t)*(1+k*t)-1-2*k*t
    check("variance slack", slack == k*k*t*t)
    count = 0
    for kappa in [Q(1,13), Q(1), Q(7,3)]:
        for tau in [Q(1,97), Q(1,3), Q(1)]:
            r = 1/(1+kappa*tau)
            if mutation == "direction":
                r = 1/r
            variance = Q(0)
            for j in range(1, 101):
                variance += tau*r**(2*j)
                check("geometric sum", variance*(1-r*r) == tau*r*r*(1-r**(2*j)))
                check("modulation variance", variance <= 1/(2*kappa))
                count += 1
    return count


def main():
    print("PC-9145 | deterministic finite checks | exact arithmetic")
    print("PASS frame rotation and Casimir coefficients:", frame(None))
    exponents(None)
    print("PASS bootstrap powers, noise scale and cone derivative")
    energy(None)
    print("PASS free algebra for (7), (25) and the dissipative square")
    weyl(None)
    print("PASS Weyl phase from two realizations and cocycle law")
    heat(None)
    print("PASS independent heat factors through degree 6 in time")
    print("PASS symbolic dual block and Gaussian squeeze cases:", squeeze(None))
    print("PASS variance polynomial and rational partial sums:", covariance(None))
    controls = [
        (frame, "rotation", "rotation signs"),
        (exponents, "bootstrap", "subquadratic bound"),
        (energy, "drift", "real identity"),
        (energy, "imaginary", "imaginary identity"),
        (energy, "square", "dissipative square"),
        (weyl, "midpoint", "Weyl midpoint"),
        (heat, "variance", "heat anticommutator"),
        (heat, "shared", "heat anticommutator"),
        (squeeze, "transpose", "dual block"),
        (squeeze, "determinant", "half density"),
        (covariance, "direction", "modulation variance"),
    ]
    for test, mutation, expected in controls:
        try:
            test(mutation)
        except Mismatch as exc:
            if str(exc) != expected:
                raise
            print("REJECT", mutation, "|", expected)
        else:
            raise RuntimeError("undetected mutation: " + mutation)
    print("PASS negative controls:", len(controls), "of", len(controls))
    print("Scope: algebra and finite bounds only. The analytic proof requires review.")


if __name__ == "__main__":
    main()

