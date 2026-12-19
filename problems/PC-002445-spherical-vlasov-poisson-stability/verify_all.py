#!/usr/bin/env python3
"""Exact algebra and two numerical certificates for proof.md. No dependencies.

This checks the identities and rational inequalities, not the analytic lemmas.
Run with python3 verify_all.py. All checks use explicit exceptions.
"""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


class CheckFailure(Exception):
    pass


def require(test, label):
    if not test:
        raise CheckFailure(label)


def reject(label, test):
    try:
        test()
    except CheckFailure:
        print("PASS  negative control rejected: " + label)
        return
    raise CheckFailure("negative control passed unexpectedly: " + label)


# Sparse rational polynomials. A monomial is a sorted tuple of variable names.
class P:
    def __init__(self, x):
        if isinstance(x, dict):
            self.t = {m: c for m, c in x.items() if c}
        elif isinstance(x, str):
            self.t = {(x,): Q(1)}
        elif isinstance(x, P):
            self.t = x.t
        else:
            self.t = {(): Q(x)} if x else {}

    def __add__(self, other):
        r = self.t.copy()
        for m, c in P(other).t.items():
            r[m] = r.get(m, 0) + c
        return P(r)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -c for m, c in self.t.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        r = {}
        other = P(other)
        for u, c in self.t.items():
            for v, d in other.t.items():
                m = tuple(sorted(u + v))
                r[m] = r.get(m, 0) + c*d
        return P(r)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(type(n) is int and n >= 0, "polynomial exponent")
        r = P(1)
        for _ in range(n):
            r = r*self
        return r

    def diff(self, rules):
        # Differentiate a product by varying one factor at a time.
        r = P(0)
        for m, c in self.t.items():
            for i, x in enumerate(m):
                r += P({m[:i] + m[i+1:]: c}) * rules[x]
        return r


def symbols(names):
    return tuple(P(x) for x in names.split())


def zero(poly, label):
    if poly.t:
        raise CheckFailure(label + " residual " + str(poly.t))


def algebra():
    s, C, B, w, wp = symbols("s C B w wp")
    e, ep, o, op, d, dp, h, hp = symbols("e ep o op d dp h hp")
    a, ap, b, bp = symbols("a ap b bp")
    k, j, z, u = symbols("k j z u")  # j=L/r^4, z=w/r, u=F/r

    def H(x, xp, c=C):
        return xp**2 - c*x**2

    def J(x, xp, y, yp, c=C, cross=4):
        return H(x, xp, c) - H(y, yp, c) - s**2*(x**2-y**2) + cross*s*xp*y

    rules = dict(s=0, ep=-(C+s**2)*e-2*s*op-B, op=-(C+s**2)*o-2*s*ep,
                 o=op, d=dp, h=hp)
    boundary = 2*(ep*d-op*h+2*s*o*d)

    def variation(cross):
        lhs = (J(e+d, ep+dp, o+h, op+hp, cross=cross)
               - J(e, ep, o, op, cross=cross) - J(d, dp, h, hp, cross=cross))
        zero(lhs - 2*B*d - boundary.diff(rules), "first variation")

    variation(4)
    print("PASS  orbit equations and polarized first variation including boundary flux")
    reject("reverse the sign of the mixed term in J", lambda: variation(-4))

    rules = dict(w=wp, wp=-C*w, a=ap, b=bp, s=0)
    x, xp, y, yp = w*a, wp*a+w*ap, w*b, wp*b+w*bp
    zero(H(x, xp) - w**2*ap**2 - (w*wp*a**2).diff(rules), "Dirichlet identity")
    flux = w*wp*(a**2-b**2)+2*s*w**2*a*b
    zero(J(x, xp, y, yp)-w**2*((ap+s*b)**2-(bp+s*a)**2)-flux.diff(rules),
         "comparison identity")
    print("PASS  Dirichlet and comparison square identities including boundary fluxes")

    # dp = -s*h/2, z' = -F/r - z^2.
    c = k-2*u+j
    v = -Q(1, 2)*s*h
    cost = (s**2+k+j)*d**2 + v**2 + 2*(v-z*d)**2
    zero(J(d, v, h, hp, c) + H(h, hp, c) + cost
         + (2*z*d**2).diff(dict(z=-u-z**2, d=v)), "curvature identity")
    m = s**2+k+j
    zero(m*(2*B*d-m*d**2) + (m*d-B)**2 - B**2, "scalar square")
    print("PASS  fixed constraint, curvature and final square completion")

    # Harmonic well U=r^2/2, B=r. Multiply both parts by s*(s^2+4).
    # r''=-r+L/r^3, w''=-C*w with C=1+3L/r^4.
    r = P("r")
    c = 1+3*j
    x, xp, xpp = -s*r, -s*w, s*(1-j)*r
    y, yp, ypp = 2*w, -2*(1-j)*r, -2*c*w
    zero(-xpp-(c+s**2)*x-2*s*yp - s*(s**2+4)*r, "harmonic even")
    zero(-ypp-(c+s**2)*y-2*s*xp, "harmonic odd")
    zero(s*y+2*xp, "harmonic constraint")
    print("PASS  exact harmonic-well response for B=r and symbolic positive s")


def integral_power(n):
    # Integral of (E-4)^n mu(E) in source Example 1, setting x=E-4.
    a = Q(2, 5)
    return (Q(9, 4)*a**(n+3)/(n+3)
            + sum(c*(1-a**(n+i+1))/(n+i+1) for i, c in enumerate([1, -2, 1])))


def exp_minus(x):
    # Taylor's theorem at zero, orders 49 (lower) and 48 (upper).
    require(isinstance(x, Q) and 0 <= x <= 6, "exponential input")
    t = total = Q(1)
    for i in range(1, 49):
        t *= -x/i
        total += t
    return total - t*x/49, total


def exterior_energy(radius, rates, coeffs):
    # Rigorous lower bound for 4*pi times the exterior Dirichlet integral.
    require(len(rates) == len(coeffs), "coefficient count")
    terms = list(zip(rates, coeffs))
    result = Q(0)
    for a, x in terms:
        for b, y in terms:
            c = a+b
            weight = x*y*a*b*(radius**2/c + 2*radius/c**2 + 2/c**3)
            lo, hi = exp_minus(c*radius)
            result += weight*(lo if weight >= 0 else hi)
    require(result > 0, "positive tail before using pi > 3")
    return 12*result


def support(n, D, A_min, mean_min, S, R):
    require(0 < S < R, "support radii")
    require(A_min*S**n > D*n*(n+1), "central source estimate")
    require(2*mean_min*(1-S/R) > D, "cutoff reached")


def examples():
    # Elementary constants use pi > 3, sqrt(2) > 7/5.
    require(Q(7, 5)**2 < 2, "sqrt(2)")
    m0 = integral_power(0)
    mean = 1+integral_power(1)/m0
    require(m0 == Q(3, 25) and mean == Q(29, 20), "Example 1 moments")
    c1 = 32*Q(7, 5)*9*Q(16, 15)
    require(Q(6, 5)**2 < mean, "root for Jensen")
    A1 = c1*m0*mean**2*Q(6, 5)
    require(A1 > 130, "Example 1 central source")
    support(6, Q(2), Q(130), mean, Q(93, 100), Q(3))
    tail1 = exterior_energy(Q(3), [Q(1)], [Q(1)])
    require(tail1 > Q(18, 100), "Example 1 exterior energy")
    print("PASS  Example 1: support radius < 3, Q_0(exp(-r)) > 0.18")

    require(Q(4, 5)**5 > Q(1, 4) and c1*m0/2 > 21, "source at U <= 3.2")
    # Maximize (2/5)t - t^4 on t >= 0 at t^3=1/10.
    require(Q(1, 10) < Q(1, 2)**3 and Q(3, 10)/2 < Q(2, 5)**2,
            "angular momentum bound")
    print("PASS  Example 1: allowed |x cross v| < 0.4 at E=3.2")
    reject("arXiv Table 1 value at E=3.2",
           lambda: require(Q("0.452787235493472") < Q(2, 5), "incompatible"))

    # Example 2, triangle peak H and exponent p.
    H = Q(3, 5)*(Q("5.1")-Q("1.9"))
    p = Q("2.01")
    require(H == Q(48, 25) and H > 1 and p > 2, "Example 2 profile")
    require(2*Q(5, 3)*H**3/(p+1) > 7, "Example 2 mass integral")
    c2 = 16*Q(7, 5)*9
    require(4**2 < 17 and c2*7*4 > 5500, "Example 2 central source")
    R = Q(3, 8)
    support(2, Q("20.2"), Q(5500), Q(17), Q(3, 20), R)
    rates = [Q(1), Q(1, 2), Q(1, 3), Q(2), Q(3), Q(4), Q(5)]
    coeffs = list(map(Q, ["41.702767064740", "-14.949618378683",
                          "4.856846351504", "-201.361293458803",
                          "571.694416252419", "-723.292461038838",
                          "327.842857021134"]))
    tail2 = exterior_energy(R, rates, coeffs)
    require(tail2 > 20, "Example 2 exterior energy")
    print("PASS  Example 2: support radius < 3/8, Q_0(test (16)) > 20")
    reject("exaggerated lower bound of 21 from the same tail estimate",
           lambda: require(tail2 > 21, "bound not established"))


if __name__ == "__main__":
    algebra()
    examples()
    print("All exact checks passed. Analytic arguments are in proof.md.")
