#!/usr/bin/env python3
"""Exact algebra checks for PC-012444. No input files, randomness or network."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial as fac


class Mismatch(Exception):
    pass


def require(label, condition):
    if not condition:
        raise Mismatch(label)


class P:
    """Finite rational Laurent polynomials. Keys are sorted (symbol, power) pairs."""
    def __init__(self, x=0):
        if isinstance(x, dict):
            self.c = {k: F(v) for k, v in x.items() if v}
        elif isinstance(x, P):
            self.c = x.c
        elif isinstance(x, str):
            self.c = {((x, 1),): F(1)}
        else:
            if not isinstance(x, (int, F)):
                raise TypeError(x)
            self.c = {(): F(x)} if x else {}

    def __add__(self, other):
        out = self.c.copy()
        for k, v in P(other).c.items():
            out[k] = out.get(k, 0) + v
        return P(out)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        out = {}
        for a, v in self.c.items():
            for b, w in P(other).c.items():
                m = dict(a)
                for s, i in b:
                    m[s] = m.get(s, 0) + i
                key = tuple(sorted((s, i) for s, i in m.items() if i))
                out[key] = out.get(key, 0) + v*w
        return P(out)

    __rmul__ = __mul__

    def __truediv__(self, other):
        d = P(other).c
        if len(d) != 1:
            raise ValueError("only monomial divisors")
        (key, value), = d.items()
        return self * P({tuple((s, -i) for s, i in key): 1/value})

    def __rtruediv__(self, other):
        return P(other) / self

    def __pow__(self, n):
        if n < 0:
            return 1/(self**(-n))
        ans = P(1)
        for _ in range(n):
            ans = ans*self
        return ans

    def __eq__(self, other):
        return self.c == P(other).c

    def low(self, variables, degree):
        return P({k: v for k, v in self.c.items()
                  if sum(i for s, i in k if s in variables) <= degree})

    def at(self, **values):
        ans = P()
        for k, v in self.c.items():
            term = P(v)
            for s, n in k:
                term *= P(values.get(s, s))**n
            ans += term
        return ans

    def dx(self, s):
        out = {}
        for k, v in self.c.items():
            m = dict(k)
            if s in m:
                n = m[s]
                m[s] -= 1
                key = tuple(sorted((a, i) for a, i in m.items() if i))
                out[key] = n*v
        return P(out)

    def integral(self, s, lo=0, hi=1):
        out = P()
        for k, v in self.c.items():
            m = dict(k)
            n = m.pop(s, 0)+1
            if n < 1:
                raise ValueError("negative power in integration")
            out += P({tuple(sorted(m.items())): v/n})*(F(hi)**n-F(lo)**n)
        return out


def sign(args):
    if len(set(args)) < len(args):
        return 0
    return (-1)**sum(u > v for i, u in enumerate(args) for v in args[i+1:])


def check(mutation=None):
    def choice(label, good, bad):
        return bad if mutation == label else good

    r, h, p, z, g, j = map(P, ("r", "h", "p", "z", "g", "j"))
    K = 1-r*r
    # Expand theta=atan(p/(f+h))/r and chi-f to the needed orders.
    t = p*r*(1-r*h+r*r*h*h)
    angle = ((t-t**3/3)/r).low("hp", 3)
    sine = (angle-angle**3/6).low("hp", 3)
    delta = h+r*p*p/2
    chi_sq = (1/r+h)**2+p*p
    metric = (r*r*chi_sq*sine**2-p*p).at(h=0).low("p", 4)
    require("angular metric", metric == -K*p**4/choice("cone", 3, 6))
    u = g-z*r
    d = j-2*r*g+2*z*r*r
    C = r*u-z*K/3
    series = ((z+g*delta+j*delta**2/2)*sine).low("hp", 3)
    require("source expansion",
            series == p*(z+u*h+d*h**2/2+choice("cubic", 1, 2)*C*p*p/2))

    # Legs 0 and 1 carry a, legs 2 and 3 carry b. Virtuality q^2 is one.
    x, y = P("x"), P("y")
    dots = {(1, 2): y/2, (1, 3): (1-x-y)/2, (2, 3): x/2}
    for i in (1, 2, 3):
        dots[0, i] = -sum(v for key, v in dots.items() if i in key)
    require("momentum conservation", sum(dots.values()) == F(-1, 2))

    def vertex(species):
        # Sum all field assignments to the two contracted pairs in (5).
        ans = P()
        for a, b, c, e in permutations(range(4)):
            if species[a] == species[b] and species[c] == species[e]:
                dot1 = dots[tuple(sorted((c, e)))]
                dot2 = dots[tuple(sorted((b, e)))]
                ans += K*(dot1-choice("cross", 1, -1)*dot2)/6
        return ans

    pole = vertex("aabb")
    require("off-shell vertex", pole == K*(x-F(1, 3)) and vertex("aaaa") == 0)
    amplitude = C-choice("pole", 1, -1)*z*pole
    # Independent graphs for g(chi)n^a in angular Cartesian coordinates n^a.
    # Pion contact, h exchange between pion pairs, and source h-pion graph.
    angular = -z*x+z*(r*(1-x))*(-r*x)/x+g*r
    require("coordinate agreement", amplitude == angular)

    # Strip pi^{-1} from Phi2, pi^{-3} from Phi3, pi^{-4} from rho3.
    phi2 = (1-x)/8
    phi3 = (phi2/16).integral("x")
    require("phase volume", phi3 == F(1, 256))
    weight = phi2/(16*phi3)
    def mean(expr):
        return (weight*expr).integral("x")
    q = x-F(1, 3)
    require("Dalitz projector", mean(1) == 1 and mean(q) == 0
            and mean(q*q) == F(1, 18) and -18*mean(q*amplitude) == z*K)
    c, a, b, w = map(P, ("c", "a", "b", "w"))
    inner = mean((c-z*K*q)*(a-w*K*q))
    identical = choice("identical", fac(3), fac(2))
    rho3 = phi3/2*(F(2, fac(2))*inner+9*c*a/identical+d*b/fac(2))
    require("three-body density",
            rho3 == (z*w*K*K/18+5*c*a/2+d*b/2)/512)
    def moment(n):
        return 4**n*fac(n)*fac(n+1)
    require("Euclidean moments", moment(2) == 192 and moment(3) == 9216)
    gram = moment(3)*rho3
    require("spectral Gram matrix", gram == z*w*K*K+45*c*a+9*d*b)
    # Free cross-contractions. Each index denotes one real species, 0 is h.
    def wick(terms):
        n = len(terms[0])
        return sum(tuple(v[i] for i in perm) == u0
                   for u0, v in product(terms, repeat=2)
                   for perm in permutations(range(n)))
    def double_laplacian(n):
        m = 2*n
        return F(m*(m-2)*(m+2)*m, 4**n)
    cubic = [(1, i, i) for i in range(1, 4)]
    require("independent Wick contractions",
            wick(cubic)*double_laplacian(3)/4 == 45
            and wick([(1, 0, 0)])*double_laplacian(3)/4 == 9
            and wick([(1, 0)])*double_laplacian(2) == 12)
    require("finite-window constant", 12*9216*4 == 442368)
    # e < 3 by bounding the tail from n=3 by a geometric series.
    require("Schwinger bound", 1+1+F(1, 2)+F(1, 6)/(1-F(1, 4)) < 3)

    # Threshold cancellation for separated scalar-pion products, (16a-c).
    background = 1+g*h+j*h*h/2
    uP = g-r
    uT = (background**2*(1-r*h)).dx("h").at(h=0)
    uH = choice("scalar_product", 2, 1)*uP-uT
    require("two-particle cancellation", uH == -r and moment(2)*uH**2/16 == 12*r*r)
    require("three-insertion formula", g*g+3*uP*uP-2*uP*uT == r*r)
    dim, L, ZL, slope = map(P, ("dim", "L", "ZL", "slope"))
    # First-order Taylor products at the reference radial vacuum.
    Zshift = ZL+choice("rescale", 1, -1)*L*slope*r*h
    uTs = ((1+dim*r*h)**2*(1-r*h)*Zshift).dx("h").at(h=0)
    uPs = ((1+dim*r*h)*(1-r*h)).dx("h").at(h=0)
    uStar = 2*ZL*uPs-uTs
    require("fixed separation", uStar == -r*(ZL+L*slope)
            and uStar**2 == r**2*(ZL+L*slope)**2)

    # Chiral product A and the kernel elimination, as identities in g and r.
    prod = (background**3).low("h", 2)
    uA = prod.dx("h").at(h=0)-r
    uW = uA-uP
    require("source rank", uW == 2*g)
    ratio = uP/uW
    require("kernel elimination", uP-choice("subtract", 1, -1)*ratio*uW == 0)
    # P^a sum_b(P^b)^2/2 at leading order, with a=1.
    p1, p2, p3 = P("p1"), P("p2"), P("p3")
    B = p1*(p1**2+p2**2+p3**2)/choice("probe", 2, 1)
    cB = B.dx("p1").dx("p2").dx("p2")
    require("cubic calibration", cB == 1 and B.dx("p1").dx("p1").dx("p1") == 3)
    cX = C.at(z=1, g=r)
    mixed = gram.at(z=1, c=cX, w=0, b=0, a=cB)
    dX = d.at(z=1, g=r)
    diag = gram.at(z=1, g=r, w=1, c=cX, a=cX, b=dX)
    require("signed recovery", 1+mixed/choice("signed", 15, 5) == r**2
            and diag == 6*K**2+9*dX**2)
    endpoints = tuple(mixed.at(r=F(i, 10)) for i in (9, 11))
    require("target endpoints", endpoints == (F(-57, 20), F(63, 20))
            and 1-F(19, 100) == F(9, 10)**2 and 1+F(19, 100) < F(11, 10)**2)

    # Winding-current trace. Use real pairs for the Gaussian integers.
    def add(l, m):
        return l[0]+m[0], l[1]+m[1]
    def mul(l, m):
        return l[0]*m[0]-l[1]*m[1], l[0]*m[1]+l[1]*m[0]
    def mm(l, m):
        return [[add(mul(l[i][0], m[0][k]), mul(l[i][1], m[1][k]))
                 for k in range(2)] for i in range(2)]
    Z, I, J, O, N = (0, 0), (0, 1), (0, -1), (1, 0), (-1, 0)
    itau = [[[Z, I], [I, Z]], [[Z, O], [N, Z]], [[I, Z], [Z, J]]]
    trace = 0
    for perm in permutations(range(3)):
        mat = mm(mm(*(itau[i] for i in perm[:2])), itau[perm[2]])
        tr = add(mat[0][0], mat[1][1])
        require("Pauli trace", tr == (2*sign(perm), 0))
        trace += tr[0]*sign(perm)
    transgression = (2*(x*x-x)).integral("x")
    require("transgression", transgression == F(-1, 3))
    current = F(trace, choice("winding", 24, 48))
    require("winding coefficient", current == F(1, 2))
    # Tensor contraction in (21), scaled to x=e1 and y=e2.
    wick_signs = 0
    for i, l, m in product(range(1, 5), repeat=3):
        eps = sign((4, i, l, m))
        wick_signs += eps*(i == 1)*((l == 2)*(m == 3)
                     - choice("vector", 1, -1)*(m == 2)*(l == 3))
    amp = current*abs(wick_signs)/2**3
    require("anomalous contraction", amp == F(1, 8))

    # Annular integral, cutoff norms and tube error in (22)-(25).
    smooth = 3*x*x-2*x**3
    first = smooth.dx("x")
    second = first.dx("x")
    require("cutoff derivatives", first == F(3, 2)-6*(x-F(1, 2))**2
            and second == 6-12*x and smooth.at(x=0) == 0 and smooth.at(x=1) == 1)
    eta = 1-smooth.at(x=4*x-1)
    lap = x*eta.dx("x").dx("x")+choice("dipole", 5, 3)*eta.dx("x")
    flux = lap.integral("x", F(1, 4), F(1, 2))/2
    require("dipole flux", flux == -2 and flux*amp == F(-1, 4))
    bound_eta = 16*6+5*4*4*F(3, 2)
    grad_w = 1+F(2, 16)*4*F(3, 2)
    bound_xi = 6+2*F(3, 2)
    error = 2*bound_eta*F(1, 16)**2+2*2*F(3, 2)+2*bound_xi
    require("tube bound", bound_eta == 216 and grad_w <= 2 and error <= 26
            and 26*F(4, 3)*2**3 == F(832, 3))
    ball = F(1, 2)*F(1, 2)**5
    require("reflection bound", ball == F(1, 64)
            and F(1, 4)*(F(3, 4)-F(1, 4)-F(1, 4))/ball == 4)
    Delta = P("Delta")
    m = 2*Delta
    require("null descendant", m*(m-2)*(m+2)*m == 16*Delta**2*(Delta**2-1))
    casimir = F(4**2-1, 2*4)
    beta = (11*4-8*F(1, 2))/3
    gamma_t = 2*casimir
    gamma_p = choice("running", -6, 6)*casimir
    require("ultraviolet exponent", beta == F(40, 3)
            and (gamma_t-gamma_p)/(2*beta) == F(9, 16))


def main():
    check()
    print("PC-012444 | Partial Result | exact rational algebra")
    print("PASS cone and source series, four-pion vertex, two coordinate systems")
    print("PASS Dalitz variance 1/18, phase volume s/(256 pi^3)")
    print("PASS spectral Gram coefficients 1,45,9 and independent Wick contractions")
    print("PASS Euclidean moments 192,9216 and finite-window constant 442368")
    print("PASS response cancellation, three-insertion and fixed-separation identities")
    print("PASS calibrated mixed coefficient -15 K, band [-57/20,63/20]")
    print("PASS winding, current contraction, dipole flux and reflection bound")
    print("PASS scalar null norm and SU(4) logarithmic exponent 9/16")
    controls = (
        ("cone", "angular metric"), ("cubic", "source expansion"),
        ("cross", "off-shell vertex"), ("pole", "coordinate agreement"),
        ("identical", "three-body density"), ("scalar_product", "two-particle cancellation"),
        ("rescale", "fixed separation"), ("subtract", "kernel elimination"),
        ("probe", "cubic calibration"), ("signed", "signed recovery"),
        ("winding", "winding coefficient"), ("vector", "anomalous contraction"),
        ("dipole", "dipole flux"), ("running", "ultraviolet exponent"),
    )
    for name, expected in controls:
        try:
            check(name)
        except Mismatch as failure:
            if str(failure) != expected:
                raise
            print("REJECT", name, "|", expected)
        else:
            raise RuntimeError("undetected mutation: "+name)
    print("PASS all positive checks and", len(controls), "negative controls")
    print("Scope: algebra only. No gauge dynamics or EFT hypotheses verified.")


if __name__ == "__main__":
    main()
