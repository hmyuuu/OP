"""Finite certificates for the PC-000607 partial result, Python standard library.

Exact rational arithmetic, including all interval endpoints. No I/O except
stdout, no random choices, parallel workers, imports of local code or network.
The analysis of flows, operators and weak limits is in proof.md.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb


class Rejected(Exception):
    """A mathematical check failed."""


def require(condition, message):
    if not condition:
        raise Rejected(message)


class Poly:
    """Sparse rational polynomials in single-character commuting variables."""

    def __init__(self, coeffs):
        self.d = {m: F(c) for m, c in coeffs.items() if c}

    @staticmethod
    def coerce(x):
        if isinstance(x, Poly):
            return x
        if not isinstance(x, (int, F)):
            raise TypeError("expected an exact scalar")
        return Poly({"": x})

    def __add__(self, other):
        terms = Counter(self.d)
        terms.update(self.coerce(other).d)
        return Poly(terms)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.d.items()})

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        terms = defaultdict(F)
        for m, a in self.d.items():
            for n, b in self.coerce(other).d.items():
                terms["".join(sorted(m + n))] += a * b
        return Poly(terms)

    __rmul__ = __mul__

    def __pow__(self, k):
        if type(k) is not int or k < 0:
            raise ValueError("expected a nonnegative power")
        out = self.coerce(1)
        for _ in range(k):
            out *= self
        return out

    def derivative(self, x):
        return Poly({m.replace(x, "", 1): m.count(x)*c
                     for m, c in self.d.items() if x in m})


def variables(names):
    return [Poly({n: 1}) for n in names]


def identity(lhs, rhs, message):
    require(not (Poly.coerce(lhs) - rhs).d, message)


def cone(eta_den=4, mass_den=4):
    # Set eta = gamma/(eta_den*(1+gamma)). Bound the two margins
    # coefficientwise after clearing positive denominators for all gamma>0.
    g, = variables("g")
    denom = eta_den*(1+g)
    angular_margin = (F(1, 2)*g)*denom - g*(1+g)
    radial_margin = denom - g
    for p in (angular_margin, radial_margin):
        require(p.d and min(p.d.values()) > 0, "cone containment")
    require(F(2, mass_den) < 1, "cone mass contradiction")


def trace_symbol(det_sign=-1, second_sign=-1):
    # At a point in orthonormal coordinates. Differentiate p1,p2
    # in tau=(x,y) at fixed zeta=(r,s), then use xi1=zeta-tau.
    r, s, x, y = variables("rsxy")
    p1 = (r-x)**2 + (s-y)**2 - 1
    p2 = x*x+y*y-1
    jac = (p1.derivative("x")*p2.derivative("y")
           - p1.derivative("y")*p2.derivative("x"))
    wedge = (r-x)*y - (s-y)*x
    identity(jac, det_sign*4*wedge, "normal Jacobian")
    identity(wedge**2 + ((r-x)*x+(s-y)*y)**2,
             (p1+1)*(p2+1), "two-dimensional Gram determinant")
    # h times derivative of the pairing divided by i. H is Hermitian,
    # so conjugating the second action transposes its formal entries.
    a, b, c, d, h = variables("abcdh")
    u, v = variables("uv")
    w, z = variables("wz")  # conjugate of the second column vector
    f, g, k, l = variables("fgkl")
    left = (a*u+b*v+h*f)*w + (c*u+d*v+h*g)*z
    right = u*(a*w+c*z+h*k) + v*(b*w+d*z+h*l)
    identity(left + second_sign*right, h*(f*w+g*z-u*k-v*l),
             "self-adjoint trace cancellation")


def gram_certificate(coefficient=2):
    # a,b,c are the pairwise scalar products of three unit vectors.
    # If their sum has length 1, then 1+a+b+c=0. Rank at most 2
    # makes the determinant vanish, forcing an antipodal pair.
    a, b, c = variables("abc")
    determinant = 1*(1-c*c) - a*(a-b*c) + b*(a*c-b)
    identity(determinant + (1+a+b+c)**2,
             coefficient*(1+a)*(1+b)*(1+c), "four-vector factorization")


def triple_rank(target=F(3, 4)):
    # Three vectors with sum zero. From the unit length of -(u+v),
    # the dot product is -1/2. Tangential changes of u,v have the
    # same determinant as u,v. Compute its square modulo the constraint.
    d, = variables("d")
    remaining_constraint = 2+2*d-1
    identity((1-d*d)-target, (F(1, 2)-d)*F(1, 2)*remaining_constraint,
             "equilateral tangent rank")
    require(target > 0, "independent tangents")


def directions():
    # A finite shell of rational unit vectors on both semicircles.
    upper = []
    for j in range(1, 14):
        t = F(j, 7)
        upper.append(((1-t*t)/(1+t*t), 2*t/(1+t*t)))
    shell = upper + [(-x, -y) for x, y in upper]
    require(len(set(shell)) == len(shell), "distinct directions")
    require(all(x*x+y*y == 1 for x, y in shell), "unit vectors")
    return shell


def pair_data():
    shell = directions()
    pairs = defaultdict(list)
    for i, (x, y) in enumerate(shell):
        for j, (u, v) in enumerate(shell):
            pairs[x+u, y+v].append((i, j))
    return shell, pairs


def shell_checks(branches=2, cross_coeff=24):
    shell, pairs = pair_data()
    n = len(shell)//2
    types = Counter()
    total = defaultdict(int)
    # Independently enumerate ordered zero sums by matching two pair sums.
    for (x, y), indices in pairs.items():
        r2 = x*x+y*y
        require(0 <= r2 <= 4, "frequency range")
        expected = 2*n if not r2 else (1 if r2 == 4 else branches)
        require(len(indices) == expected, "ordered branch multiplicity")
        for i, j in indices:
            v, w = shell[i], shell[j]
            cross = v[0]*w[1] - v[1]*w[0]
            require(4*cross*cross == r2*(4-r2), "branch discriminant")
            for k, l in pairs[-x, -y]:
                ids = (i, j, k, l)
                coeffs = Counter(ids)
                require(all(coeffs[m] == coeffs[m+n] for m in range(n)),
                        "opposite arc labels")
                tag = tuple(sorted(set(m % n for m in ids)))
                types[tag] += 1
                total[r2] += 1
    require(len(types) == n+comb(n, 2), "all balanced monomials")
    for tag, count in types.items():
        require(count == (6 if len(tag) == 1 else cross_coeff),
                "balanced monomial coefficient")
    # Flat trigonometric polynomial, all Fourier coefficients equal to 1.
    # Convolution gives the exact measure for the square. It also detects
    # the missing atom correction if one applies Wick on a discrete shell.
    mass = sum(total.values())
    require(mass == 3*len(shell)**2-3*len(shell), "flat atom correction")
    require(sum(r*mult for r, mult in total.items()) == F(4, 3)*mass,
            "flat PDE second moment")
    require(total[0] == (2*n)**2 and total[4] == 2*n, "flat endpoints")
    return n, mass


def wick_checks(wick=3, collinear=F(1, 3), diagonal=-6):
    # Generate all unordered splits independently of any numerical prefactors.
    splits = [((0, j), tuple(k for k in range(1, 4) if k != j))
              for j in range(1, 4)]
    signs = (1, 1, -1, -1)  # arc, arc, antipodal arc, antipodal arc
    direct = sum(all(signs[i] != signs[j] for i, j in sp) for sp in splits)
    same = sum(all(signs[i] == signs[j] for i, j in sp) for sp in splits)
    require((direct, same) == (2, 1), "localized positivity coefficients")
    # y,y,z,z sends the two kinds of measures to different frequencies.
    yslot = (1, 1, 0, 0)
    wick_zero = sum(all(yslot[i] == yslot[j] for i, j in sp) for sp in splits)
    coll_r = Counter(abs(sum(yslot[i] for i in pair) -
                         sum(yslot[i] for i in other))
                     for pair, other in splits)
    require(wick_zero == 1 and coll_r == {0: 2, 2: 1}, "intensity atoms")
    require(wick == len(splits) and collinear*len(splits) == 1,
            "pairing normalization")
    x, b = variables("xb")  # x=A-1 and b=mass of B, both nonnegative
    D = wick*(1+x)+b-3
    V = wick_zero*(1+x)+coll_r[0]*collinear*b-1
    identity(3*V-D, b, "lower variance slack")
    identity(2*D-3*V, 3*x, "upper variance slack")
    s, t = variables("st")
    identity(12*(s+t)**2+diagonal*(s*s+t*t),
             6*(s*s+t*t)+24*s*t, "semicircle fourth powers")
    inv_n, = variables("n")
    identity(12*F(1, 2)**2 + diagonal*F(1, 2)*inv_n,
             3-3*inv_n, "semicircle limit bound")


def spectral_checks(pde=F(4, 3), endpoint=3):
    # Laurent constant coefficients of (2+z+z^-1)^k compared with
    # the independent beta integral recurrence for r=2|cos(theta/2)|.
    law = {0: 1}
    moment = F(2)
    for k in range(41):
        require(2*law[0] == moment == 2*comb(2*k, k),
                "radial even moments")
        if k == 1:
            interior_second = moment
        shifted = Counter()
        for i, c in law.items():
            for offset, mult in ((-1, 1), (0, 2), (1, 1)):
                shifted[i+offset] += mult*c
        law = shifted
        moment *= F(4*(2*k+1), 2*k+2)
    # Differentiate u^2 and u^3 before deriving the multiplier.
    u, = variables("u")
    identity((u**2).derivative("u")**2,
             pde*(u**3).derivative("u"), "PDE multiplier")
    c, A = variables("cA")
    L = 3*A+endpoint*c
    identity(pde*L, interior_second*A+4*c, "upper endpoint law")
    identity(L-2*A-c, A+2*c, "lower endpoint law")
    require(pde/4 == F(1, 3), "divergent-mass endpoint")


def atan_bounds(q, length=72):
    # Rigorous alternating series enclosure of arctan(1/q), q>=2.
    require(q >= 2 and length % 2 == 0, "alternating series domain")
    low = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(length))
    return low, low+F(1, (2*length+1)*q**(2*length+1))


def interval_check(scale=8):
    # [6/5,8/5], using half angles 1/3,1/2 and difference tangent 1/7.
    a, b = F(1, 3), F(1, 2)
    require((2*a/(1+a*a), 2*b/(1+b*b)) == (F(3, 5), F(4, 5)),
            "half-angle endpoints")
    require((b-a)/(1+a*b) == F(1, 7) and (a+b)/(1-a*b) == 1,
            "angle addition")
    l2, u2 = atan_bounds(2)
    l3, u3 = atan_bounds(3)
    l7, u7 = atan_bounds(7)
    pi_low, pi_high = 4*(l2+l3), 4*(u2+u3)
    require(3 < pi_low < pi_high < 4, "pi enclosure")
    lo = max(scale*l7/pi_high, 8*(l2-u3)/pi_high)
    hi = min(scale*u7/pi_low, 8*(u2-l3)/pi_low)
    require(lo <= hi and hi-lo < F(1, 10**42), "two interval derivations")
    unit = 10**16
    left = lo*unit//1
    right = -((-hi*unit)//1)
    require(right == left+1, "outward rounding")
    return f"[0.{left:016d}, 0.{right:016d}]"


def main():
    print("PC-000607 | finite exact certificates")
    cone()
    print("PASS  cone inclusion and strict graph contradiction")
    trace_symbol()
    print("PASS  transverse symbol Jacobian, Gram norm, trace cancellation")
    gram_certificate()
    print("PASS  zero-sum factorization for four planar unit vectors")
    triple_rank()
    print("PASS  squared tangent determinant for the three-point transfer")
    n, mass = shell_checks()
    print(f"PASS  {2*n} rational directions, {mass} ordered resonances, flat endpoints")
    wick_checks()
    print("PASS  paired and collinear terms, variance bounds, semicircle estimate")
    spectral_checks()
    print("PASS  radial moments k=0..40, PDE multiplier, endpoint masses")
    bounds = interval_check()
    print(f"PASS  spectral mass on [6/5,8/5] in {bounds}")
    controls = [
        ("wide graph cone", cone, {"eta_den": 1}, "cone containment"),
        ("nonstrict graph mass", cone, {"mass_den": 2}, "cone mass contradiction"),
        ("reversed Jacobian", trace_symbol, {"det_sign": 1}, "normal Jacobian"),
        ("wrong adjoint sign", trace_symbol, {"second_sign": 1},
         "self-adjoint trace cancellation"),
        ("wrong Gram factor", gram_certificate, {"coefficient": 1},
         "four-vector factorization"),
        ("collinear triple", triple_rank, {"target": 0}, "equilateral tangent rank"),
        ("one ordered branch", shell_checks, {"branches": 1},
         "ordered branch multiplicity"),
        ("halved mixed count", shell_checks, {"cross_coeff": 12},
         "balanced monomial coefficient"),
        ("double collinear weight", wick_checks, {"collinear": F(2, 3)},
         "pairing normalization"),
        ("omit diagonal correction", wick_checks, {"diagonal": 0},
         "semicircle fourth powers"),
        ("wrong PDE constant", spectral_checks, {"pde": F(3, 2)}, "PDE multiplier"),
        ("wrong upper endpoint", spectral_checks, {"endpoint": 2}, "upper endpoint law"),
        ("half spectral mass", interval_check, {"scale": 4}, "two interval derivations"),
    ]
    rejected = 0
    for name, test, args, reason in controls:
        try:
            test(**args)
        except Rejected as exc:
            require(str(exc) == reason, f"unexpected rejection of {name}")
            print(f"REJECT  {name} -> {exc}")
            rejected += 1
        else:
            raise Rejected(f"negative control passed: {name}")
    require(rejected == len(controls) and rejected >= 5, "negative control count")
    print(f"PASS  {rejected}/{len(controls)} negative controls rejected as specified")
    print("Scope: finite identities and interval checks only. See proof.md for analysis.")


if __name__ == "__main__":
    main()

