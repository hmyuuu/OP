#!/usr/bin/env python3
"""Exact checks of the formal identities in the PC-90351 argument.

No external data, numerical ODE solver, network, or packages are needed.
Only the indicated algebra is tested. This is not a proof assistant.
"""
from fractions import Fraction as Q
import sys


class Poly:
    """Sparse Laurent polynomials over Q, with named indeterminates."""

    def __init__(self, arg):
        if isinstance(arg, dict):
            self.data = {m: Q(x) for m, x in arg.items() if x}
        elif isinstance(arg, Poly):
            self.data = arg.data
        elif isinstance(arg, str):
            self.data = {((arg, 1),): Q(1)}
        else:
            self.data = {(): Q(arg)} if arg else {}

    def __add__(self, other):
        out = self.data.copy()
        for m, x in Poly(other).data.items():
            out[m] = out.get(m, 0) + x
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -x for m, x in self.data.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = {}
        rhs = Poly(other).data
        for m, x in self.data.items():
            for n, y in rhs.items():
                powers = dict(m)
                for a, e in n:
                    powers[a] = powers.get(a, 0) + e
                p = tuple(sorted((a, e) for a, e in powers.items() if e))
                out[p] = out.get(p, 0) + x * y
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if not isinstance(exponent, int):
            raise TypeError("Integer powers required")
        if exponent < 0:
            if len(self.data) != 1:
                raise ValueError("Only nonzero monomials are invertible")
            (m, x), = self.data.items()
            return Poly({tuple((a, e * exponent) for a, e in m): x**exponent})
        out = Poly(1)
        for _ in range(exponent):
            out = out * self
        return out

    def __truediv__(self, other):
        return self * Poly(other)**-1

    def __rtruediv__(self, other):
        return Poly(other) * self**-1

    def derivative(self, rates):
        out = Poly(0)
        for m, x in self.data.items():
            for a, e in m:
                if a in rates:
                    out += Poly({m: x * e}) * rates[a] / Poly(a)
        return out

    def reduced(self):
        # Clear powers of C in denominators, then use C^2 = 1 - S^2.
        shift = max([0] + [-dict(m).get("C", 0) for m in self.data])
        out = Poly(0)
        for m, x in self.data.items():
            factors = dict(m)
            n = factors.pop("C", 0) + shift
            out += (Poly({tuple(sorted(factors.items())): x})
                    * C**(n % 2) * (1 - S**2)**(n // 2))
        return out.data


def symbols(names):
    return tuple(Poly(n) for n in names.split())


class Mismatch(Exception):
    pass


def equal(label, a, b):
    residue = (Poly(a) - b).reduced()
    if residue:
        raise Mismatch(f"{label} failed with residual {residue}")
    print("PASS", label)


def reject(label, a, b):
    try:
        equal(label, a, b)
    except Mismatch:
        print("REJECTED negative control |", label)
        return
    raise RuntimeError(f"Undetected error in {label}")


r, S, C, p = symbols("r S C p")
# p = f_t, t = log r. Equation (4) determines this derivation.
rates = {"r": r, "S": C*p, "C": -S*p, "p": (1-r**2)*S*C}


def dt(expr):
    return Poly(expr).derivative(rates)


def rigidity():
    equal("profile constraint under (4)", dt(S**2 + C**2), 0)
    b = S**-2
    a = -dt(b)/2
    equal("multiplier on M vanishes", b*p - a*S/C, 0)
    # X=b*m_t-a*(m-e3/c). Derive delta E from the two parts of X.
    # T, F are squared cylinder derivative lengths, l is c^2.
    T, F, l, zt, za, Et = symbols("T F l zt za Et")
    en = (T + F + r**2*l)/2
    delta = (b*(Et - r**2*l) + dt(b)*T
             - a*(T + F + zt**2 + za**2 + r**2*(l - 1))
             - dt(a)*zt)
    J = a*(2*T + zt**2 + za**2) + dt(a)*zt + b*r**2*l - a*r**2
    W = b*(F-T+r**2*l)/2 + a*zt
    equal("(11) multiplier density", delta, dt(b)*en + b*Et - J)
    equal("(11) boundary expression", b*en - (b*T-a*zt), W)
    reject("(11) reversed z_t boundary sign", b*en - (b*T-a*zt), W-2*a*zt)
    # With l=e^(-2z), T=l/(1-l)*z_t^2 + (1-l)*Phi_t^2.
    equal("coefficient coth(z) after clearing 1-l", 2*l + (1-l), 1+l)
    # Hessian of q^2*coth(z) with the positive common denominators cleared.
    # Let x = coth(z), hence x' = 1-x^2, x'' = 2*x*(x^2-1).
    x, q = symbols("x q")
    jp = (x*q**2).derivative({"x": 1-x**2})
    jpp = jp.derivative({"x": 1-x**2})
    equal("convexity determinant", 2*x*jpp - jp.derivative({"q": 1})**2,
          4*(x**2-1)*q**2)
    q0 = -dt(C)/C
    x0 = (1+C**2)/S**2
    h = p**2/S**4 + (1-r**2)*C**2/S**2
    equal("supporting slope j_q", 2*a*x0*q0 + dt(a), h)
    jz = a*(1-x0**2)*q0**2 - 2*b*r**2*C**2
    equal("supporting equation h_t = j_z", dt(h), jz)
    reject("missing derivative of coth(z)", dt(h), -2*b*r**2*C**2)
    # The reference has neither a time phase nor any phi derivative of z.
    ref_W = b*(S**2-p**2+r**2*C**2)/2 + a*q0
    ref_J = a*(2*p**2+q0**2) + dt(a)*q0 + b*r**2*C**2 - a*r**2
    equal("reference cylinder identity pointwise", dt(ref_W), ref_J)
    k, A, B = symbols("k A B")
    origin_W = (B-A+1)/(2*k**2) + A/k**2
    origin_ref = 1/(2*k**2) + 1
    correction = (2/k**2)*(A-k**2)/2
    equal("origin remainder is a difference of equal means",
          origin_W - origin_ref - correction, (B-A)/(2*k**2))


def stability():
    # Ambient expansion for eta=(C*U e_r + V e_phi, -S*U).
    U, V, ut, vt, ua, va = symbols("U V Ut Vt Ua Va")
    radial = (C*ut-S*p*U)**2 + vt**2 + (S*ut+C*p*U)**2
    angular = (C*ua-V)**2 + (va+C*U)**2 + (S*ua)**2
    ambient = ((radial + angular)/r**2 + S**2*U**2
               - ((p**2+S**2)/r**2+C**2)*(U**2+V**2))
    P = (C**2-S**2)*(r**-2-1)
    Pv = (C**2-p**2)/r**2-C**2
    split = ((ut**2 + vt**2 + ua**2 + va**2 + 2*C*(U*va-V*ua))/r**2
             + P*U**2 + Pv*V**2)
    equal("(12)-(13) full quadratic form", ambient, split)
    reject("halved angular coupling", ambient, split-C*(U*va-V*ua)/r**2)

    def radial_op(y, potential):
        return -dt(dt(y))/r**2 + potential*y

    equal("radial positive supersolution", radial_op(p, P), 2*S*C)
    equal("rotation zero mode", radial_op(S, Pv), 0)
    y, z = p/r, S/r
    equal("translation mode U", radial_op(y, P+1/r**2)-2*C*z/r**2, 0)
    equal("translation mode V", radial_op(z, Pv+1/r**2)-2*C*y/r**2, 0)
    equal("coupled ground state square",
          y*z*(U/y - V/z)**2, z/y*U**2 + y/z*V**2 - 2*U*V)
    n, = symbols("n")
    diff = (n**2-1)*(U**2+V**2) - 4*(n-1)*C*U*V
    lower = (n-1)**2*(U**2+V**2)
    equal("higher Fourier frequencies",
          diff-lower, (n-1)*((1+C)*(U-V)**2 + (1-C)*(U+V)**2))


def matching():
    # Physical colatitude angle theta, with y=cos(theta), s=sin(theta).
    # For log chord length the angular circulation coefficient is (1+y)/2.
    y, = symbols("y")
    equal("Laplacian of log chord off the pole",
          ((1+y)/2).derivative({"y": -1}), -Q(1, 2))
    equal("antipodal sum in north polar coordinates",
          (1+y)/2 - (1-y)/2, y)
    l, J, dchi, m = symbols("sin2 J dchi mass")
    equal("(18) exterior pointwise expansion",
          (1-l)*(J+dchi)**2 + l*m,
          J**2 + l*(m-J**2) + 2*J*dchi + (1-l)*dchi**2 - 2*l*J*dchi)
    K, eps, rho, beta = symbols("K eps rho beta")
    error = (K**2-1)/eps**2 + K**2 - 2*beta/rho - beta**2
    equal("(19) metric and connection correction along angular direction",
          K**2*(eps**-2+1) - (1/rho+beta)**2, eps**-2-rho**-2+error)
    # g0 = sigma*(pi/2-f), sin(g0) cos(g0) = sigma*C*S.
    U = Poly("U")
    for sign in (-1, 1):
        equal(f"(19) flat tail equation, sign {sign}",
              -sign*dt(p), (r**2-1)*sign*C*S)
        # Inside the disk U is the coefficient in the f direction.
        # Outside, differentiate arcsin(sigma*C) in that direction.
        dg = sign*(-S*U)/S
        inner = p*U
        outer = -(-sign*p)*dg
        equal(f"(15)+(19) boundary cancellation, sign {sign}", inner+outer, 0)
        reject(f"outward normal reversed, sign {sign}", inner-outer, 0)
    equal("renormalized tail", (S**2-1)/r + r*C**2, (r-1/r)*C**2)
    log2, logd, logeps, logT, gamma = symbols("log2 logd logeps logT gamma")
    # Energies divided by pi. Delta = T*epsilon, each mean log chord = log2-1/2.
    bulk = 4*(log2-Q(1, 2))
    circles = -2*(logT+logeps+logd)
    total = 2 + bulk + circles + 2*(logT+gamma)
    equal("(20)-(21) finite part including both centers",
          total, 2*(log2-logeps+gamma) + 2*(log2-logd))
    reject("omitted position cost", total, 2*(log2-logeps+gamma))
    b, = symbols("b")
    for sign in (-1, 1):
        equal(f"(23) opposite core signs, north {sign}, units pi*I",
              4*b*sign + 4*(-b)*(-sign), 8*b*sign)


if __name__ == "__main__":
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run with Python optimizations disabled.")
    print("Exact Laurent-polynomial checks over Q, with C^2 + S^2 = 1")
    rigidity()
    stability()
    matching()
    print("All algebraic checks passed. Analytic estimates require the proof.")

