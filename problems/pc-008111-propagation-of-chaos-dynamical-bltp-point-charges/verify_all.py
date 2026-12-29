#!/usr/bin/env python3
"""Exact companion checks for proof.md. No files, random input or third-party modules."""
from fractions import Fraction as Q
from math import factorial, comb

HALF = Q(1, 2)


def require(value, message):
    if not value:
        raise AssertionError(message)


class Poly:
    """Sparse polynomials over Q with string indeterminates."""

    def __init__(self, terms):
        self.c = {m: Q(v) for m, v in terms.items() if v}

    def __add__(self, other):
        out = self.c.copy()
        for m, c in as_poly(other).c.items():
            out[m] = out.get(m, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        for a, x in self.c.items():
            for b, y in as_poly(other).c.items():
                m = tuple(sorted(a + b))
                out[m] = out.get(m, 0) + x*y
        return Poly(out)

    __rmul__ = __mul__

    def deriv(self, jets):
        # Derivation along a map variable -> first jet, by Leibniz's rule.
        out = Poly({})
        for m, c in self.c.items():
            for k, var in enumerate(m):
                out += Poly({m[:k]+m[k+1:]: c}) * jets[var]
        return out


def as_poly(a):
    return a if isinstance(a, Poly) else Poly({(): a})


def var(s):
    return Poly({(s,): 1})


def zero(p, name):
    require(not as_poly(p).c, name)


I = range(3)


def vec(name):
    return [var(name+str(i)) for i in I]


def dot(a, b):
    return sum(a[i]*b[i] for i in I)


def cross(a, b):
    return [a[j]*b[k]-a[k]*b[j] for j, k in [(1, 2), (2, 0), (0, 1)]]


def curl(d):
    return [d[j][k]-d[k][j] for j, k in [(1, 2), (2, 0), (0, 1)]]


def jet(phi, a, d, h):
    out = {"phi": phi}
    for name, v in (("A", a), ("D", d), ("H", h)):
        out.update({name+str(i): v[i] for i in I})
    return out


def check_stress(flux_sign=1, mass_momentum=1, ampere=1):
    # 4*pi absorbed in charge and current. L is the squared field mass.
    # Free local jets with div H=0, curl A=H and rho=div D+L*phi.
    L, phi = var("L"), var("phi")
    a, d, h, j = map(vec, ("A", "D", "H", "j"))
    da = [[var("a%d%d" % (min(i, k), max(i, k))) for k in I] for i in I]
    for i, k, l in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        da[k][l] += HALF*h[i]
        da[l][k] -= HALF*h[i]
    dp = vec("dp")
    dd = [vec("dD%d" % i) for i in I]
    dh = [vec("dH%d" % i) for i in I]
    dh[2][2] = -dh[0][0]-dh[1][1]
    rho = sum(dd[i][i] for i in I)+L*phi
    space = [jet(dp[i], da[i], dd[i], dh[i]) for i in I]
    dt = jet(-sum(da[i][i] for i in I),
             [-d[i]-dp[i] for i in I],
             [curl(dh)[i]-j[i]+ampere*L*a[i] for i in I],
             [-v for v in curl(dd)])
    for jets in space+[dt]:
        jets["L"] = 0
    field = HALF*(dot(d, d)+dot(h, h))
    energy = field + HALF*L*(phi*phi+dot(a, a))
    mom = [cross(d, h)[i]+mass_momentum*L*phi*a[i] for i in I]
    diag = field + HALF*L*(phi*phi-dot(a, a))
    flux = [[(diag if i == k else 0)-d[i]*d[k]-h[i]*h[k]
             +flux_sign*L*a[i]*a[k] for k in I] for i in I]
    zero(energy.deriv(dt)+sum(mom[i].deriv(space[i]) for i in I)+dot(j, d),
         "energy divergence")
    for i in I:
        zero(mom[i].deriv(dt)+sum(flux[i][k].deriv(space[k]) for k in I)
             +rho*d[i]+cross(j, h)[i], "momentum divergence")
    # Check cancellation in the stress difference before integrating it.
    e, b = vec("E"), vec("B")
    du, hu = [d[i]-e[i] for i in I], [h[i]-b[i] for i in I]
    for i in I:
        zero(cross(d, h)[i]-cross(du, hu)[i]
             -cross(d, b)[i]-cross(e, h)[i]+cross(e, b)[i], "mixed flux")
        for k in I:
            for x, y, u in ((d, e, du), (h, b, hu)):
                zero(x[i]*x[k]-u[i]*u[k]-x[i]*y[k]-y[i]*x[k]+y[i]*y[k],
                     "quadratic cancellation")


def check_kernel(cone=4, radial=HALF, sign=-1, tail=-2):
    # The power series in the text gives c_(l+1)/c_l =
    # -kappa^2/(4(l+1)(l+2)). Check the ODE for symbolic l after clearing.
    l = var("index")
    zero(4*l*(l+1)+8*(l+1)-4*(l+1)*(l+2), "kernel ODE recurrence")
    require(cone*HALF == 2, "cone delta")
    # Spatial gradient and time derivative of z = h^2-|b|^2.
    u, b, h = vec("u"), vec("b"), var("h")
    for i in I:
        zero(2*b[i]-2*h*u[i]-tail*(h*u[i]-b[i]), "tail electric")
        zero(cross([-2*x for x in b], u)[i]-tail*cross(b, u)[i], "tail magnetic")
    # Straight cone relation after dividing by h^2 and clearing gamma^2.
    # v = |w|^2, c = n.w. The factor d is 1-c.
    v, c = var("v"), var("c")
    zero((1-v)*(1-2*c+v)+(c-v)*(c-v)-(1+sign*c)*(1+sign*c),
         "boosted cone distance")
    # Boosted angular field has magnetic part w cross electric part.
    for i in I:
        zero(cross(u, [b[k]-u[k] for k in I])[i]-cross(u, b)[i],
             "boosted magnetic")
    # Numerator of the subtracted radial scalar in the dimensionless radius.
    coeff = [int(m == 0)-Q((-1)**m, factorial(m))
             -(Q((-1)**(m-1), factorial(m-1)) if m else 0)
             -radial*int(m == 2) for m in range(4)]
    require(coeff == [0, 0, 0, -Q(1, 3)], "radial cancellation")
    # Interval enclosures on 0 <= z <= 1 at kappa=1. Alternating terms
    # of derivatives d=0,1,2 decrease, by the ratio bound for symbolic l=d+n.
    n = var("n")
    for d in range(3):
        zero(4*(n+1)*(n+d+2)-4*(d+2)-4*n*(n+d+3), "series ratio")
        terms = [Q(factorial(m), factorial(m-d)) /
                 (2**(2*m+1)*factorial(m)*factorial(m+1)) for m in (d, d+1)]
        low, high = terms[0]-terms[1], terms[0]
        require(0 < low <= high <= HALF, "derivative enclosure")
        if d == 0:
            require((low, high) == (Q(7, 16), HALF), "k interval")
        if d == 1:
            require((2*low, 2*high) == (Q(11, 96), Q(1, 8)), "L interval")


def check_odd(angular_bias=0):
    # Generic odd angular term (the denominator is even) on every unordered
    # displacement pair. With arbitrary symbolic weights only self cancels.
    w = vec("w")
    for i in I:
        for k in I:
            a, s = var("angular"), var("regular")
            b = 0 if i == k else a
            paired = (s+b+angular_bias)+(s-b+angular_bias)
            zero(w[i]*w[k]*(paired-2*s), "odd self cancellation")


def check_jacobians(time_sign=1, magnetic_sign=1):
    # Implicit cone derivative, multiplied through by 1 - n.u.
    n, u, y = vec("n"), vec("u"), vec("y")
    d = 1-dot(n, u)
    ds = [time_sign]+[-x for x in n]
    for i in range(4):
        # Derivative of t-s-|x-q(s)| with ds represented by numerator only.
        dx = 0 if i == 0 else n[i-1]
        zero(d*(int(i == 0)-dx)-ds[i]+dot(n, u)*ds[i],
             "retarded implicit derivative")
    for i in I:
        zero(-ds[i+1]-u[i]*ds[0]-(n[i]-u[i]), "boundary electric")
        zero(cross(ds[1:], u)[i]-magnetic_sign*cross(u, n)[i],
             "boundary magnetic")
    # With g=1-|u|^2, the gradient of R is
    # (g*y+u*(u.y))/(g*R). Check the projected gradient and curl.
    g = 1-dot(u, u)
    grad = [g*y[i]+u[i]*dot(u, y) for i in I]
    for i in I:
        zero(grad[i]-u[i]*dot(u, grad)-g*y[i], "boosted electric projection")
        zero(cross(u, grad)[i]-g*cross(u, y)[i], "boosted curl")
    # (I-u u^T)(g I+u u^T)=g I. These matrices occur in the two
    # derivatives of the relativistic velocity-momentum change of variables.
    for i in I:
        for k in I:
            zero(sum((int(i == j)-u[i]*u[j])*(g*int(j == k)+u[j]*u[k])
                     for j in I)-g*int(i == k), "inverse velocity Jacobians")


def check_scaling(charge=Q(-1, 2), field=Q(-1, 2), diagonal=1):
    require(charge-field == 0 and charge+field == -1 and 2*charge == -1,
            "charge normalization")
    # Compare every bilinear coefficient. Numerators over n*(n-1).
    for n in range(2, 35):
        for i in range(n):
            for j in range(n):
                require(1-diagonal*int(i == j) == int(i != j), "pair diagonal")
        require(n*n-n == n*(n-1), "pair count")
    n = var("N")
    zero(n*n-n-n*(n-1), "symbolic pair count")


def check_stop(alpha=Q(1, 16), response=2):
    # alpha bounds C(T+b), response counts the selected and central labels.
    require(0 < alpha < 1, "absorption")
    amp = 1/(1-alpha)
    loss = response*alpha*amp
    require(loss < 1 and 1/(1-loss) <= Q(15, 13) and 2/(1-loss) <= 3,
            "relative slice inverse")
    # The rational majorant e < 3 follows by the factorial tail:
    # 1 + 1 + 1/2 + sum_(j>=0) 1/(6*4^j).
    e_upper = Q(5, 2)+Q(1, 6)/(1-Q(1, 4))
    require(e_upper < 3 and e_upper*27/162 <= HALF, "count threshold")
    # Integer cross-check of the binomial bound at every m up to 96.
    for n in range(1, 97):
        for m in range(1, n+1):
            require(comb(n, m)*m**m <= (3*n)**m, "binomial bound")


def check_powers(a=Q(15, 16), b=Q(7, 16), c=Q(2), partners=4,
                 log_factor=32):
    # r=N^-a, u=N^-b, l=N^-c. Every independent grid costs one r^-1.
    require(c > a > b > 0, "ordered scales and time cover")
    dimensions = 3
    small = 2+c-dimensions*c
    slow = 2+a-dimensions*(a+b)
    many = 1+partners+partners*a-dimensions*partners*a
    outer = 1+a-log_factor
    field_grid = 4*HALF-log_factor
    require(max(small, slow, many) <= -Q(19, 16) < -1, "summable failure")
    require(outer < -4 and field_grid < -4, "grid union costs")
    require(a-1 < 0 and 2*b-1 < 0, "row integrals vanish")
    # Powers for a shell of the occupation bound:
    # O(u^-1) blocks, O(r/u) time per block, then divide by N*r.
    z = var("shell")
    zero(b+(-z+b)+z-1-(2*b-1), "inner shell exponent")
    # Dyadic geometric sums used in both outer distance and field bounds.
    for k in range(0, 65):
        radii = [Q(1, 2**i) for i in range(k+1)]
        require(sum(r*r for r in radii) <= Q(4, 3)
                and sum(1/r for r in radii) <= 2/radii[-1], "dyadic sums")
    return (small, slow, many, a-1, 2*b-1)


def main():
    check_stress()
    print("PASS  Maxwell and Proca energy, 3 momentum identities, stress cancellation")
    check_kernel()
    print("PASS  cone and interior kernel, boost, radial and curl signs")
    print("PASS  kappa=1, 0<=z<=1: k in [7/16,1/2], L in [11/96,1/8]")
    check_jacobians()
    print("PASS  retarded derivatives, boundary fields and inverse velocity Jacobians")
    check_odd()
    check_scaling()
    print("PASS  odd trace, charge scaling and distinct-label weights")
    check_stop()
    print("PASS  stopping absorption, relative inverse <= 15/13, count bounds")
    powers = check_powers()
    print("PASS  failure powers (minimum, slow, four neighbors):",
          ", ".join(map(str, powers[:3])))
    print("PASS  row powers before logarithms (outer, inner):",
          ", ".join(map(str, powers[3:])))
    # A mutation counts only if it fails the indicated mathematical check.
    controls = [
        ("reverse Proca stress", check_stress, {"flux_sign": -1}, "momentum divergence"),
        ("omit mass momentum", check_stress, {"mass_momentum": 0}, "energy divergence"),
        ("reverse Ampere mass", check_stress, {"ampere": -1}, "energy divergence"),
        ("halve cone delta", check_kernel, {"cone": 2}, "cone delta"),
        ("reverse retarded sign", check_kernel, {"sign": 1}, "boosted cone distance"),
        ("omit radial subtraction", check_kernel, {"radial": 0}, "radial cancellation"),
        ("reverse interior sign", check_kernel, {"tail": 2}, "tail electric"),
        ("reverse time derivative", check_jacobians, {"time_sign": -1}, "retarded implicit derivative"),
        ("reverse boundary curl", check_jacobians, {"magnetic_sign": -1}, "boundary magnetic"),
        ("even angular bias", check_odd, {"angular_bias": 1}, "odd self cancellation"),
        ("unscaled charge", check_scaling, {"charge": 0}, "charge normalization"),
        ("keep equal labels", check_scaling, {"diagonal": 0}, "pair diagonal"),
        ("large stop threshold", check_stop, {"alpha": HALF}, "relative slice inverse"),
        ("slow encounter scale", check_powers, {"b": Q(1, 4)}, "summable failure"),
        ("zero inner decay", check_powers, {"b": HALF}, "row integrals vanish"),
        ("coarse minimum bound", check_powers, {"c": Q(3, 2)}, "summable failure"),
        ("insufficient count tail", check_powers, {"log_factor": 4}, "grid union costs"),
    ]
    for label, test, args, reason in controls:
        try:
            test(**args)
        except AssertionError as exc:
            require(str(exc) == reason, "unexpected rejection: "+label)
            print("REJECT  "+label+" ("+reason+")")
        else:
            raise AssertionError("mutation survived: "+label)
    print("PASS  all positive checks and %d expected rejections" % len(controls))
    print("Scope: exact companion checks, not formal verification of the analytic proof.")


if __name__ == "__main__":
    main()
