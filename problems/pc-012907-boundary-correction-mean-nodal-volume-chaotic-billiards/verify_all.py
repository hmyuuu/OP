#!/usr/bin/env python3
"""PC-12907. Exact algebra certificates, no file inputs, concurrency or network."""
from fractions import Fraction as F


class Failure(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Failure(label)


# Sparse Q-polynomials. Keys are exponent tuples for Laurent series or
# sorted strings of variables for ordinary polynomials. Scalar division only.
class Poly:
    def __init__(self, data, zero=""):
        self.z = zero
        self.p = {k: F(v) for k, v in data.items() if v}

    def make(self, v):
        if isinstance(v, Poly):
            check(self.z == v.z, "polynomial ring")
            return v
        return Poly({self.z: v}, self.z)

    def __eq__(self, other):
        return self.p == self.make(other).p

    def __add__(self, other):
        data = self.p.copy()
        for k, v in self.make(other).p.items():
            data[k] = data.get(k, 0) + v
        return Poly(data, self.z)

    __radd__ = __add__

    def __neg__(self):
        return -1 * self

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        q, data = self.make(other), {}
        for i, a in self.p.items():
            for j, b in q.p.items():
                if self.z == "":
                    k = "".join(sorted(i + j))
                else:
                    k = (i[0] + j[0], i[1] + j[1])
                data[k] = data.get(k, 0) + a*b
        return Poly(data, self.z)

    __rmul__ = __mul__

    def __truediv__(self, number):
        return self * (F(1)/number)

    def __pow__(self, degree):
        check(isinstance(degree, int) and degree >= 0, "nonnegative power")
        out = self.make(1)
        for _ in range(degree):
            out = out*self
        return out

    def diff(self, name):
        check(self.z == "", "differentiate ordinary polynomial")
        return Poly({k.replace(name, "", 1): v*k.count(name)
                     for k, v in self.p.items() if name in k})

    def avg(self):
        check(self.z == (0, 0), "Fourier mean")
        return self.p.get(self.z, F(0))


def symbols(names):
    return tuple(Poly({letter: 1}) for letter in names)


def closed_formula(fault):
    # Check the numerator after differentiation of p_i/R and clearing R^3.
    u, x, y, z, a, b, c, d, e, f = symbols("uxyzabcdef")
    p = (x, y, z)
    H = ((a, b, c), (b, d, e), (c, e, f))
    r2 = u*u + sum(v*v for v in p)
    div = 0
    for i in range(3):
        def derivative(poly):
            return (p[i]*poly.diff("u") +
                    sum(H[i][j]*poly.diff(t) for j, t in enumerate("xyz")))
        div += r2*derivative(p[i]) - p[i]*derivative(r2)/2
    php = sum(p[i]*H[i][j]*p[j] for i in range(3) for j in range(3))
    check(-div == u*(r2-u*u) + (-php if fault == "Hessian" else php)
          - (a+d+f)*r2, "closed-form numerator")
    # z is a formal coefficient of inverse rho. The limiting flux is 1.
    wall = -1 if fault == "flux" else 1
    check((1-0)*z/2 - wall*z/2 == 0, "wall cancellation")


def hermite(fault):
    # Derive (14) using Gaussian radial moments with the norm-biased law.
    # x=u^2, y=|p|^2. Clear the factor s+2 from the fourth moment.
    s, x, y = symbols("sxy")
    tilt = -(x+s*y)/2
    second = (s+1)*y/2
    fourth_scaled = 3*s*(s+1)*(s+3)*y*y/24
    check(tilt+second == (y-x)/2, "second degree")
    lhs = (s+2)*(tilt**2/2 + tilt*second) + fourth_scaled
    raw = 3 if fault == "raw" else 1
    rhs = (s+2)*(raw*x*x/8-x*y/4) - s*y*y/8
    check(lhs == rhs, "Hermite shift")
    # Replace the integrated mixed term via the Green identity.
    divisor = 2 if fault == "Green" else 3
    check(F(1, 8)-F(1, 4*divisor) == F(1, 24), "integrated quartic")
    # Centering the Wick contraction (21). T = gradient trace perturbation,
    # D = trace of its matrix perturbation squared, U = squared cross block.
    a, t, d, v = symbols("atdv")
    pair = 1 if fault == "pairings" else 2
    full = (3*(1+a)**2*(s+2) - 2*(s+2)*((1+a)*(1+t)+pair*v)
            - s*(1+t)**2 - 2*(1+2*t+s*d))
    centered = 3*a*a*(s+2) - 2*(s+2)*(a*t+2*v) - s*(t*t+2*d)
    check(full+4*(s+2)*(t-a) == centered, "Wick centering")
    # (26) via E[(theta^T B theta)^2]=(T^2+2D)/(s(s+2)).
    angular = ((s+2)*(3*a*a-2*a*t-4*v) - s*(t*t+2*d))
    check(angular == centered, "conditional norm expansion")


def wall_algebra(fault):
    # s=2. Strip the common pi*t denominator from the two leading waves.
    r, q = symbols("rq")
    da, tr, tr2 = -r, r, r*r
    wick = 3*da**2/8 - (da*tr+2*q*q)/4 - (tr**2+2*tr2)/16
    check(wick == 7*r*r/16 - q*q/2, "reflected plane")
    mean = (wick.p["qq"]+wick.p["rr"])/2
    harmonic = (wick.p["rr"]-wick.p["qq"])/2
    check((mean, harmonic) == (F(-1, 32), F(15, 32)), "planar oscillation")
    duration = F(1) if fault == "coherence" else 1-F(1, 2)
    check(mean*duration == F(-1, 64), "square-root logarithm")
    # (28) clear beta moments with den=(2s-3)(2s-1).
    s, X = symbols("sX")
    tau = 2*X-1
    check(3+2*tau-4*X == 1, "cosine-sine cancellation")
    den = (2*s-3)*(2*s-1)
    moment1 = 2*s-1
    moment2 = 1 if fault == "beta" else 3
    # The bracket (2X-1)^2+2X^2+2(1-X)^2/(s-1).
    bracket = ((s-1)*(den-4*moment1+6*moment2)
               + 2*(den-2*moment1+moment2))
    cleared = (s+2)*(s-1)*den - s*bracket
    check(cleared == 2*(s-1)*(4*s*s-11*s+3), "all-dimension pairing")
    check(4*(s+3)**2-11*(s+3)+3 == 4*s*s+13*s+6, "positive for s>=3")
    half_axis = F(1, 2)
    dilation = 1 if fault == "dilation" else 2
    # Coefficient in units of pi. m_3=1/2, integral of m_3^2 is 1/2.
    q3 = 2*half_axis/dilation * F(1, 2) * F(4*9-11*3+3, 4*5*3*5)
    check(q3 == F(1, 200), "Plancherel scale")


def widths(fault):
    # k^exponent at w=k^alpha for power costs in (24).
    # Exponents are affine in alpha. Checking both endpoints suffices.
    for a in (F(1, 2), F(1)):
        cut = F(-1, 2)
        small = 2-2*a + 2*cut
        large = 2-2*a-2 - 2*cut
        check(small == large == 1-2*a and small <= 0, "split error powers")
        check((1-a)/2-a <= 0 and 1-a-a <= 0, "cross error powers")
        check((-1-a)/2 <= -a, "metric error power")
    # (30) is the polynomial identity for the signed approximate inverse.
    t, a, b, x = symbols("tabx")
    for count in (1, 2, 5, 16):
        inverse = sum((1-t)**i for i in range(count))
        check(1-t*inverse == (1-t)**count, "finite inverse")
    # master statistic = X_gamma - (1-gamma) after scaling by b log(k)/k
    shift = a-b if fault == "transfer" else b-a
    check(x+shift-(1-a) == x-(1-b), "two-width shift")
    check((F(3, 4)-F(1, 2))/32/2 == F(1, 256), "limsup constant")


# Exact toy regression only (not evidence of chaotic behavior).
# Dirichlet square (0,pi)^2. Laurent coefficients of 2 sin(mx) sin(ny).
# Derivative coefficients below omit the factor i, restored on squaring.
def mode(m, n):
    return Poly({(i*m, j*n): F(-i*j, 2) for i in (-1, 1)
                 for j in (-1, 1)}, (0, 0))


def grad(f):
    return tuple(Poly({k: v*F(k[i], 5) for k, v in f.p.items()}, (0, 0))
                 for i in range(2))


def square(f, g):
    return -sum(u*v for u, v in zip(grad(f), grad(g)))


def poly4(f):
    norm2 = square(f, f)
    check((f*f*norm2).avg()*3 == (f**4).avg(), "mixed Green on doublet")
    full = (f**4/8-f*f*norm2/4-norm2**2/16).avg()
    check(full == (f**4/24-norm2**2/16).avg(), "reduced doublet")
    return full


def doublet(fault):
    f, g = mode(3, 4), mode(4, 3)
    sine = F(3, 5)
    cosine = F(1, 5) if fault == "rotation" else F(4, 5)

    def test_basis(u, v):
        check((u*u).avg() == (v*v).avg() == 1 and (u*v).avg() == 0,
              "orthonormality")
        check(square(u, u).avg() == square(v, v).avg() == 1, "energy")
        a = (u*u+v*v)/2
        U, V = grad(u), grad(v)
        c = [(u*U[i]+v*V[i])/2 for i in range(2)]
        C = [[-(U[i]*U[j]+V[i]*V[j])/2 for i in range(2)] for j in range(2)]
        tr = C[0][0]+C[1][1]
        tr2 = sum(w*w for row in C for w in row)
        wick = (3*a*a/8-(a*tr-2*sum(z*z for z in c))/4-(tr*tr+2*tr2)/16).avg()
        empirical = (poly4(u)+poly4(v))/2
        # Independently polarize P on two independent normal coefficients.
        mixed = (poly4(u+v)+poly4(u-v))/2-2*empirical
        check(wick == (6*empirical+mixed)/4, "Wick polarization")
        return empirical, wick

    empirical, wick = test_basis(f, g)
    rotated, paired = test_basis(cosine*f+sine*g, cosine*g-sine*f)
    check(paired == wick and empirical != rotated, "basis sensitivity")
    return empirical, rotated, wick


def run(fault=None):
    closed_formula(fault)
    hermite(fault)
    wall_algebra(fault)
    widths(fault)
    return doublet(fault)


def main():
    empirical, rotated, wick = run()
    print("PC-12907 | exact rational and polynomial certificates")
    print("PASS  divergence numerator, jump/flux signs, Green identity")
    print("PASS  shifted Hermite coefficients, centered Wick and conditional norm")
    print("PASS  planar constant and oscillation in units 1/(pi*t): -1/32, 15/32")
    print("PASS  square-root window in units S*log(k*ell)/(pi*V*k): -1/64")
    print("PASS  dimension identity and positivity for s >= 3, Q3/pi = 1/200")
    print("PASS  collar powers, signed reaveraging algebra, limsup constant 1/256")
    print(f"PASS  square doublet: empirical {empirical}, rotated {rotated}, paired {wick}")
    controls = (("Hessian", "closed-form numerator"),
                ("flux", "wall cancellation"),
                ("raw", "Hermite shift"),
                ("Green", "integrated quartic"),
                ("pairings", "Wick centering"),
                ("coherence", "square-root logarithm"),
                ("beta", "all-dimension pairing"),
                ("dilation", "Plancherel scale"),
                ("transfer", "two-width shift"),
                ("rotation", "orthonormality"))
    for fault, expected in controls:
        try:
            run(fault)
        except Failure as exc:
            check(str(exc) == expected, "wrong rejection for " + fault)
            print(f"EXPECTED FAIL  {fault} -> {expected}")
        else:
            raise Failure("mutant survived: " + fault)
    print(f"PASS  {len(controls)}/{len(controls)} invalid variants rejected")
    print("Scope: finite identities only. Analytic arguments are in proof.md.")


if __name__ == "__main__":
    main()

