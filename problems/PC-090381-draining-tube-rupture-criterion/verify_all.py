#!/usr/bin/env python3
"""Exact algebra checks for the coupled slope criterion in PC-90381."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Run without -O or -OO")


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


class Poly:
    """Sparse polynomial over Q. A monomial is a sorted tuple of (name, order)."""
    def __init__(self, data):
        if isinstance(data, dict):
            self.d = {m: q for m, q in data.items() if q}
        else:
            self.d = {(): Q(data)} if data else {}

    @staticmethod
    def cast(x):
        return x if isinstance(x, Poly) else Poly(x)

    def __add__(self, other):
        out = self.d.copy()
        for m, q in self.cast(other).d.items():
            out[m] = out.get(m, 0) + q
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -q for m, q in self.d.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = self.cast(other)
        out = {}
        for m, p in self.d.items():
            for n, q in other.d.items():
                k = tuple(sorted(m+n))
                out[k] = out.get(k, 0) + p*q
        return Poly(out)

    __rmul__ = __mul__


def symbols(names):
    return [Poly({((name, 0),): Q(1)}) for name in names.split()]


def dz(p, order=1):
    for _ in range(order):
        out = {}
        for m, q in p.d.items():
            for i, (name, j) in enumerate(m):
                n = tuple(sorted(m[:i] + m[i+1:] + ((name, j+1),)))
                out[n] = out.get(n, 0) + q
        p = Poly(out)
    return p


def identity(diff, label):
    check(not diff.d, label)
    print("PASS", label)


def reject(diff, label):
    check(bool(diff.d), "negative control passed the identity: " + label)
    print("REJECTED", label, "-", len(diff.d), "nonzero coefficients")


def mobility():
    h, ht, p1, p2, p = symbols("h ht p1 p2 p")
    a, b, c, d, e, f = symbols("a b c d e f")
    n = [[a,b,c], [b,d,e], [c,e,f]]
    pressure, scale, rate = (p1,p2,p), (1,1,h), (0,0,ht)
    # Half of the quadratic form from differentiating both gap factors.
    term = sum(pressure[i]*n[i][j]*pressure[j] *
               (rate[i]*scale[j]+scale[i]*rate[j])*Q(1,2)
               for i in range(3) for j in range(3))
    g = -(c*p1 + e*p2 + f*h*p)
    identity(term + p*g*ht, "two mobility factors give -p g h_t")
    reject(term - p*g*ht, "opposite sign for the mobility derivative")


def dynamics():
    # Independent formal functions, with V chosen so the area law holds.
    u, s, H, U, g, w = symbols("u S H U g w")
    k = s*g
    V = dz(k) - s*w
    W = H*w
    Ht = W + dz(H)*g
    ht = dz(H*k)
    identity(ht - s*Ht - H*V, "area law with the transported part removed")
    c = Q(5,4)
    R = (u, s - H*Q(1,2), s + H*Q(1,2))
    Rt = (U, V - Ht*Q(1,2), V + Ht*Q(1,2))
    tension = (25, Q(5,2), Q(5,2))
    lhs = sum(t*r*y*dz(y,2) for t,r,y in zip(tension,R,Rt))
    lhs -= c*ht*g*dz(H,3)
    f1 = u*U
    f2 = s*V + Q(1,4)*H*Ht
    j = H*dz(k)
    a = dz(H)*k
    residual = (H*dz(H,3)*k*w + 2*H*dz(H,2)*dz(k)*(w+dz(g))
                + H*dz(H)*(dz(k,2)*w+dz(k)*dz(g,2))
                - dz(H)*dz(H)*dz(k)*dz(g))
    boundary = (25*f1*dz(U) + 5*f2*dz(V)
                + c*(ht*dz(W)-dz(a)*W+dz(H)*dz(H)*dz(g)*k))
    rhs = (-25*dz(f1)*dz(U)-5*dz(f2)*dz(V)-c*dz(j)*dz(W)
           + c*residual + dz(boundary))
    identity(lhs-rhs, "full principal identity including the total derivative")
    reject(lhs-rhs+c*ht*g*dz(H,3), "suppress the singular mobility term")
    reject(lhs-rhs+2*c*dz(H)*dz(H)*dz(k)*dz(g),
           "reverse the sign of the squared-slope term")
    m = (25*u*dz(U)*dz(U) + 5*s*dz(V)*dz(V)
         + 2*c*H*dz(V)*dz(W) + c*s*dz(W)*dz(W))
    squares = sum(t*r*y*y for t,r,y in zip(tension,R,(
        dz(U), dz(V)-Q(1,2)*dz(W), dz(V)+Q(1,2)*dz(W))))
    identity(m-squares, "coercive form in the three radii")
    b1 = dz(u)*U
    b2 = dz(s)*V + Q(1,4)*(dz(H)*Ht+H*(dz(H,2)*g+dz(H)*dz(g)))
    b3 = dz(s)*W + dz(H)*V
    error = 25*b1*dz(U) + 5*b2*dz(V) + c*b3*dz(W)
    identity(25*dz(f1)*dz(U)+5*dz(f2)*dz(V)+c*dz(j)*dz(W)-m-error,
             "remainder of the coercive form")
    # Check the second integration by parts on the mixed curvature term.
    y = dz(k)*(w+dz(g))
    identity(H*dz(H,2)*y+dz(H)*dz(H)*y+H*dz(H)*dz(y)-dz(H*dz(H)*y),
             "removal of H'' from the mixed product")


def moments():
    # Compare -4 h^(-5) q' with the integrated formula, modulo a
    # derivative, multiplying the result by h^6 to stay polynomial.
    h, H, V, b, d = symbols("h H V b d")
    q = h*V-h*h*b*(dz(H,3)+d)
    bulk = (-5*h*h*dz(V) + 20*h*h*dz(h)*b*d
            -20*(h*h*dz(b*dz(h))-4*h*b*dz(h)*dz(h))*dz(H,2))
    # Primitive is -4 h^-5 q + h^-4 (5 V + 20 h' b H'').
    y = 5*V+20*dz(h)*b*dz(H,2)
    derivative = -4*h*dz(q)+20*dz(h)*q + h*h*dz(y)-4*h*dz(h)*y
    identity(-4*h*dz(q)-bulk-derivative, "inverse fourth moment, cleared denominators")
    reject(-4*h*dz(q)-bulk-derivative+5*h*h*dz(V),
           "omit the transport divergence")


def exponents():
    # On a terminal dyadic shell of length r, use
    # sup A <= C r^-a and int Z^2 <= C r^(-2a).
    a = Q(1,16)
    b = (Q(1,2)-a)/2
    check(1-2*a > 0 and Q(1,2)-2*a > 0, "time summability")
    check(2*b-2*a > a, "inverse moment contradiction")
    check(Q(3,2) < 2 and 2*Q(3,4) == Q(3,2), "Young exponents")
    print("PASS dyadic exponents: uniform trace", b,
          "and inverse moment lower growth", 2*b-2*a, ">", a)


if __name__ == "__main__":
    print("Scope: exact polynomial identities and exponent checks only.")
    print("The analytic estimates and the contact question are not machine-certified.")
    mobility()
    dynamics()
    moments()
    exponents()
