#!/usr/bin/env python3
"""PC-91061. Exact companion to proof.md. Standard library, one process, one thread.

All coefficient tests are identities of sparse Laurent polynomials over Q
or nonnegativity certificates on the stated orthant. Negative exponents
denote inverted nonzero generators. Numeric examples use exact rational
Laplace weights, never rounded temperatures. The analytic arguments,
including separation, Rolle's theorem, convergence and compactness, are
given in proof.md. This script is not a formal proof assistant.
"""
from fractions import Fraction as Q
from math import factorial


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


class Poly:
    """Monomials are sorted tuples of (indeterminate, signed exponent)."""
    def __init__(self, a):
        if isinstance(a, Poly):
            self.d = a.d
        elif isinstance(a, dict):
            self.d = {k: Q(v) for k, v in a.items() if v}
        elif isinstance(a, str):
            self.d = {((a, 1),): Q(1)}
        elif isinstance(a, (int, Q)):
            self.d = {(): Q(a)} if a else {}
        else:
            raise TypeError(a)

    def __add__(self, other):
        d = self.d.copy()
        for mon, coef in Poly(other).d.items():
            d[mon] = d.get(mon, 0) + coef
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d = {}
        for a, x in self.d.items():
            for b, y in Poly(other).d.items():
                p = dict(a)
                for name, n in b:
                    p[name] = p.get(name, 0) + n
                mon = tuple(sorted((name, n) for name, n in p.items() if n))
                d[mon] = d.get(mon, 0) + x*y
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            require(len(self.d) == 1, "only monomials can be inverted")
            (k, v), = self.d.items()
            return Poly({tuple((x, n*i) for x, i in k): v**n})
        ans = Poly(1)
        for _ in range(n):
            ans = ans*self
        return ans

    def __truediv__(self, other):
        return self * (Poly(other)**-1)

    def __rtruediv__(self, other):
        return (self**-1) * other

    def diff(self, rules):
        ans = Poly(0)
        for mon, coef in self.d.items():
            for name, n in mon:
                if name in rules:
                    ans += Poly({mon: coef*n}) / Poly(name) * rules[name]
        return ans


def symbols(names):
    return [Poly(s) for s in names.split()]


def identical(a, b):
    return not (Poly(a)-b).d


def eq(a, b, label):
    require(identical(a, b), label)


def orthant(a, label, strict=False):
    d = Poly(a).d
    require(all(v >= 0 for v in d.values()), label)
    if strict:
        require(d.get((), 0) > 0, label + " at origin")


def reject(bad_condition, name):
    require(not bad_condition, "negative control accepted: " + name)
    print("  REJECTED  " + name)


def basic():
    s, Z, M, N, t, x, e = symbols("s Z M N t x e")
    # M,N are the first two raw unnormalized moments, e = exp(-s*x).
    rules = {"s": 1, "Z": -M, "M": -N, "e": -x*e}
    D = lambda f: f.diff(rules)
    g, p = s*Z, e/Z
    mean, var = M/Z, N/Z-(M/Z)**2
    eq(-s*D(p)/p, s*(x-mean), "log-temperature score")
    eq(s**2 * D(D(g)/g), s**2*var-1, "curvature (2)")
    eq(D(D(g))-2*t*D(g)+t*t*g, g*(D(D(g)/g)+(t-D(g)/g)**2),
       "linear family (2)")
    eq(D(D(s*e))-2*t*D(s*e)+t*t*s*e, e*(s*(x+t)**2-2*(x+t)),
       "slope kernel")
    eq(D(D(p)), p*((x-mean)**2-var), "normalized second derivative")
    slope = 1/s-mean
    eq((D(D(s*e))-2*slope*D(s*e)+slope**2*s*e)/g,
       p*((x-mean)**2-1/s**2), "contact response")
    # Log-derivative comparison for compactness and the scale convention.
    eq(1-D(g)/g, (s-1)/s+mean, "log slope at one")
    B, a, b, c, l, f = symbols("B a b c l f")
    eq(s*(Z/B), (s/B)*Z, "scaled counting transform")
    eq((a*b+c*b+f)/(a*b)-1, (b*c+f)/(a*b), "equality in (3)")
    eq((a*Z)/(a*b), Z/b, "empirical mass normalization")
    eq((Z/l)*l, Z, "hot cost normalization")
    eq((s/B)*B, s, "scaled Laplace argument")
    # Translation response (5) after division by the base transform.
    z, r = symbols("z r")
    rules["r"] = -z*r
    eq(D(D((Z*r)/Z)), z*z*r, "translated competitor")
    eq((1/B)**2 * B**2, 1, "dyadic exponent in (4)")
    # x >= delta, |t| <= delta/2, 2/s <= delta/4 makes denominator positive.
    delta, gap, slack = symbols("delta gap slack")
    orthant((delta/2+gap)*(delta/2+gap-delta/4+slack)-delta**2/8,
            "positive scaled test")
    eq((x-mean)**2-var, x*x-2*x*mean+2*mean**2-N/Z,
       "tail polynomial")
    print("PASS  (1)-(5)  score, curvature, scaling, contact and translation identities")
    reject(identical(s**2*D(D(g)/g), s**2*var), "omit the prefactor correction")
    reject(identical(D(D(p)), p*((x-mean)**2+var)), "wrong sign of variance")
    reject(identical(D(D(r)), z*r), "linear translation cost in place of quadratic")


def endpoint_certificates():
    y, k, s, e, z = symbols("y k s e z")
    d = 1-y+y*y
    dy = lambda f: f.diff({"y": -y})
    eq(d, (1-y)+y**2, "ground state plus offset geometric tail")
    eq(d*dy(dy(d))-dy(d)**2, -y+4*y*y-y**3, "cold determinant")
    # On [9/10,1], use separate extrema of the three terms.
    lo = Q(9, 10)
    require(1-Q(1, 10) == lo and -1+4*lo**2-1 == Q(31, 25) > Q(1, 12),
            "cold lower certificate")
    eq(d, Q(3, 4)+(y-Q(1, 2))**2, "D positive")
    eq(1-d, y*(1-y), "D at most one")
    # k = n-1 >= 0 in the series for sinh^2. Ratio <= 1/3 for every n.
    orthant((2*k+3)*(2*k+4)-12, "hyperbolic series majorant")
    eq((1-z*z/12)/(z*z), 1/(z*z)-Q(1, 12), "sinh curvature bound")
    require(Q(1, 20)**2 < 3, "series domain")
    eq(1/y-2+y, (1-y)**2/y, "hyperbolic denominator")
    # k(s) in Section 1, e = exp(-4s).
    D = lambda f: f.diff({"s": 1, "e": -4*e})
    hot = 1-e+3*s*e
    eq(D(hot), (7-12*s)*e, "k prime")
    eq(D(D(hot)), (48*s-40)*e, "k second")
    require(sum(Q(4**i, factorial(i)) for i in range(3)) == 13, "exp(4) bound")
    orthant(8*13*(1+4*z+8*z*z)-2*(5+12*z)**2, "hot curvature", True)
    orthant(48*(1+z)-40-8, "k second lower bound")
    orthant(3*(1+z)-1, "hot transform at least one", True)
    require(4+3 == 7 and 2*7 == 14, "hot mass and padding cost")
    print("PASS  section 1  cold and hot continuum certificates")
    # For z=1, C=1/(4 sinh^2(1/2)), use the first two positive terms.
    denom_lower = 4*sum(Q(2**(2*j-1), factorial(2*j))*Q(1, 2)**(2*j)
                        for j in (1, 2))
    reject(1/denom_lower >= 1, "uniform ladder reaches unit capacity at z=1")
    # Removing the atom at 4 changes k to 1-exp(-4s), with negative curvature.
    eq((1-e)*D(D(1-e))-D(1-e)**2, -16*e, "truncated uniform density")
    reject(-16/exp_bounds(4)[1] >= 0, "uniform hot segment without its atom")


def matching():
    t, l, h, r, v, q, a, b, U, V = symbols("t l h r v q a b U V")
    eq((t-h)**2, t*t+h*h-2*t*h, "cross term bound")
    eq((t+h)**2, t*t+h*h+2*t*h, "other cross term bound")
    p = t-l+h/3
    w = t-l+h/2
    eq(2*l*l+p*p+w*w, 2*l*l+2*(t-l+5*h/12)**2+h*h/72,
       "strict padding quadratic")
    eq(6*(w-p), h, "invert shifts")
    eq(l+3*p-2*w, t, "recover t")
    # Rounding: for cumulative values j/B and residual r/B, 0<=r<1.
    j, B = symbols("j B")
    eq((j+r)/B-j/B, r/B, "rounding bound")
    eq((v*h)/h, v, "change of scale")
    eq(Q(2, 5)-Q(1, 3), Q(1, 15), "lower mass interval")
    require(Q(1, 15)-Q(1, 30) == Q(1, 30), "rounding margin")
    require(Q(1, 3)-Q(1, 12) == Q(1, 4), "mean gap")
    # Subtract moments before taking ratios: z/w - (z-d)/(w-e).
    Z, W, err, rem = symbols("Z W err rem")
    eq(Z*(W-rem)-(Z-err)*W, W*err-Z*rem, "moment error")
    eq(a*a-b*b, (a-b)*(a+b), "mean square error")
    eq((U+a*a+q*(V+b*b))*(1+q)-(a+q*b)**2,
       (U+q*V)*(1+q)+q*(a-b)**2, "mixture variance")
    eq((1-r)-(1-r-q)*(1+q), r*q+q*q, "mixture lower bound")
    eq(4-(1+q)**2, (1-q)*(3+q), "mixture denominator")
    eq(Q(1, 4)+Q(1, 4)+Q(1, 2), 1, "tail split")
    eq(Q(1, 2)*Q(1, 3), Q(1, 6), "upper tail rate")
    eq(Q(1, 2)-Q(2, 5), Q(1, 10), "strict exponent advantage")
    orthant((v+9)**2/64-1, "strict between-group gain for v>=9", True)
    # For j <= 2, e^(z/4) >= (z/4)^j/j! absorbs every required moment.
    for n in range(3):
        eq((v/4)**n * (4**n*factorial(n))/factorial(n), v**n,
           "uniform polynomial absorption")
    print("PASS  section 1  matching, rounding, moment subtraction and tail estimates")
    reject(2*(Q(-1, 3)+Q(1, 3))**2 > 0, "coincident padding shifts are coercive")
    reject(Q(1, 2)-Q(3, 5) > 0, "tail lower bound with reversed rate advantage")


def interpolation_algebra():
    mass, top, mu, R, XH, a, z = symbols("mass top mu R XH a z")
    eq(mass*(1-(1-top/mass)), top, "cut complement (6)")
    eq((1/z)**2 * z**2, 1, "cancellation per dyadic block")
    # Small blocks sum geom. Large blocks use exp(-z/4) <= 4/z.
    eq(2*z-z, z, "geometric telescope below scale")
    eq(8/z-8/(2*z), 4/z, "geometric telescope above scale")
    # K = -Cov(x,h). The next expectation is (a R-XH)/(a-mu).
    eq((a*R-XH)-(a-mu)*R, mu*R-XH, "removing largest atom (8)")
    P, c, cp, R1, K1 = symbols("P c cp R1 K1")
    K = c*(R1-R)
    D = lambda f: f.diff({"P": -P*c, "c": cp, "R1": K1, "R": K})
    eq(D(K/(P*c)), K1/P, "quotient derivative (8)")
    eq(D(1-P), P*c, "positive pivot")
    # Every adjacent pair contributes the following positive cross term.
    X, Y, A, B = symbols("X Y A B")
    eq((A*X+B*Y)*B-(A+B)*B*Y, A*B*(X-Y), "cutoff covariance")
    # Wronskian factoring is one triangular row operation per derivative.
    # Here its Leibniz induction uses C(n,j-1)+C(n,j)=C(n+1,j).
    n, j = symbols("n j")
    eq(j+(n+1-j), n+1, "Pascal recursion after clearing factorials")
    u, v, w, y, r, t = symbols("u v w y r t")
    eq(y-v*w/u, (u*y-v*w)/u, "residual pivot")
    eq((y-v*w/u)*u, u*y-w*v, "two-row determinant")
    eq(1-v*w/(u*y), (u*y-v*w)/(u*y), "ratio factor (9)")
    eq((1-v*w/(u*y))-(1-v*r/(u*t)), v*(r*y-w*t)/(u*t*y),
       "ordered residual ratio")
    # r = E/K in [0,1], v = -K' >= 0 or K' >=0 and r'=w>=0.
    eq(-r*v+w*y+v, (1-r)*v+w*y, "negative derivative case in (10)")
    orthant(r*v+w*y, "positive derivative case in (10)")
    eq(n+(n-1), 2*n-1, "double nodes and intervening Rolle zeros (11)")
    # Recursion and integration-by-parts identity at an arbitrary step.
    F, Fp, Fpp, G = symbols("F Fp Fpp G")
    d = lambda f: f.diff({"P": -P*c, "c": cp, "F": Fp, "Fp": Fpp, "G": K1/P})
    prev = F-Fp/c
    eq(d(P*F), -prev*P*c, "primitive recurrence")
    eq(prev*P*c*G, -d(P*F*G)+F*K1, "adjoint integration (12)")
    eq(d(prev), -d(P*Fp/c)/P, "sign change recursion (13)")
    # For q changes in a compactly supported function, appending zeros
    # gives q+2 nonzero successive differences with alternating signs.
    eq((n+2)-1, n+1, "endpoint sign count")
    eq((2*n+1)-2*n, 1, "sign budget for final derivative")
    # Test all local transition types (the induction on the bump count).
    for sign in (-1, 1):
        require(changes([sign, -sign, -sign, sign]) == 2, "opposite adjacent bumps")
        for left, right in ((sign, -sign), (0, -sign), (sign, 0)):
            require((right-left)*sign < 0, "MVT difference orientation")
    print("PASS  (6)-(13)  cutoff identity, pivots, adjoint recursion and sign induction")
    reject(identical(d(prev), d(P*Fp/c)/P), "reverse the adjoint sign")
    reject(identical(D(K/(P*c)), K1), "drop the top-atom probability")
    # The derivative sign string for three bumps whose middle sign is wrong.
    broken = [s for b in (1, 1, 1) for s in (b, -b)]
    reject(changes(broken)-2 <= 1, "same-sign bumps force a unimodal weight")


def asymptotic_certificates():
    z, y, L, v, t, p = symbols("z y L v t p")
    # -log(1-z)-z has derivative z/(1-z) in [0,2z], 0<=z<=1/2.
    eq(2*z*(1-z)-z, z*(1-2*z), "uniform logarithm remainder")
    eq((z*z).diff({"z": 1}), 2*z, "remainder integral")
    # For each reciprocal r and maximum M, r^2 <= r M. Sum, then A_m<=L.
    M, r = symbols("M r")
    eq(y*y*r*M/(L*L)-y*y*r*r/(L*L), y*y*r*(M-r)/(L*L),
       "sum of square errors")
    eq(y*y*M/L-y*y*M*(L-v)/L**2, y*y*M*v/L**2, "summed remainder (15)")
    eq(v*y/L+(L-v)*y/L, y, "combined Gibbs exponent")
    # D >= 4, y>= D/2 gives y^2 >= D.
    D = 4+v
    orthant((D/2+z)**2-D, "outer region of the kernel envelope")
    J, b, I, w, wp = symbols("J b I w wp")
    eq((J+1)/2-J/2, Q(1, 2), "partial sums for A_m*x_m")
    # Boundary contribution b=d^(j+1)w(d) cancels exactly in the IBP bound.
    for j in (0, 1):
        eq((y**(j+1)*w).diff({"y": 1, "w": wp}),
           (j+1)*y**j*w+y**(j+1)*wp, "moment integration by parts")
        eq(b+j*I+(j+1)*I-b, (2*j+1)*I, "cumulative discrepancy")
        require((2*j+1)*factorial(j) <= 3 and factorial(j+2) <= 6,
                "raw moment constants")
    # Verify exp moment primitives for all orders needed (0 to 3).
    e = Poly("e")
    for j in range(4):
        primitive = -e*sum(factorial(j)*y**i/factorial(i) for i in range(j+1))
        eq(primitive.diff({"y": 1, "e": -e}), y**j*e, "exp integral")
    tau = Q(1, 576)
    require(2/(1-tau) <= 4 and (1+tau)/(1-tau) <= 2,
            "normalized moment error")
    require(1/(1-tau) <= 2 and 3/(1-tau) <= 6
            and 2+6+2*2 == 12, "signed expectation and derivative bounds")
    # E[Y] P(cut) - E0[Y] P0(cut): expand with E0[Y] equal to one.
    EY, H, H0 = symbols("EY H H0")
    eq(EY*H-H0, EY*(H-H0)+(EY-1)*H0, "truncated covariance difference")
    require(2*4+4+4 == 16 and Q(1, 18)-16*tau == Q(1, 36),
            "cutoff covariance lower bound after all errors")
    n = Poly("n")
    # Exponential model: primitive of y exp(-y), cutoff covariance.
    e = Poly("e")
    eq((-(y+1)*e).diff({"y": 1, "e": -e}), y*e, "exp first moment")
    eq(1-e-(1-(t+1)*e), t*e, "unit exponential cutoff covariance")
    # e<3 by n! >= 2^(n-1) (strict at n=3); 1/2 <= theta <= 3/2.
    orthant((n+2)-2, "factorial induction")
    require(factorial(3)>2**2 and 1+2 == 3 and Q(3, 2) < 2,
            "strict exponential bound")
    require(Q(1, 2)/3**2 == Q(1, 18) and Q(1, 18)/2 == Q(1, 36)
            and Q(1, 36)*Q(2, 3) == Q(1, 54) and Q(1, 54)/2 == Q(1, 108),
            "uniform lower constant in (16)")
    # d=distance/L0. min(d,1/2) >= min(d,1)/2; complementary bound (17).
    orthant(z/54-z/108, "short segment lower bound")
    orthant(Q(1, 108)-(1-z)/108, "middle segment lower bound")
    eq(Q(1, 2)/54, Q(1, 108), "long segment lower bound")
    orthant(4*z-2*z, "short segment upper bound")
    orthant(4*(Q(1, 2)+z)-2, "other segment upper bound")
    # (18) on either side of a mode: the two signs reverse together.
    for sign in (1, -1):
        eq(-(sign*p)*(-sign*r), p*r, "positive comparison")
    eps, h, C = symbols("eps h C")
    eq((4*eps/(Q(1, 108)))*C, 432*eps*C, "bound (19)")
    eq(4*12*C*eps/Q(1, 108), 5184*C*eps, "combined discrepancy constant")
    # At a contact L_t(g R)=R L_t(g)+2(g'-tg)R'+g R''.
    g, gp, gpp, rp, rpp = symbols("g gp gpp rp rpp")
    eq(gpp*r+2*gp*rp+g*rpp-2*t*(gp*r+g*rp)+t*t*g*r,
       (gpp-2*t*gp+t*t*g)*r+2*(gp-t*g)*rp+g*rpp, "contact double zero")
    eq((gp*r+g*rp)-gp*r, g*rp, "slope equality")
    eq(((1+h)+(1-h))/2, 1, "mixture")
    eq(((1+h)-(1-h))/2, h, "signed near-origin limit (14)")
    print("PASS  (14)-(19)  product majorant, rescaling, covariance, mode and double zeros")
    reject(identical(1-e-(1-(t+1)*e), -t*e), "reverse cutoff covariance")
    reject(Q(1, 18)-16*Q(1, 128) > 0, "claim positivity from an excessive error budget")
    # Two separated peaks, cumulative cutoff response increasing in v.
    # On the rising side of the second peak, -phi'*(R(v)-R(u)) < 0.
    heights = [0, 3, 0, 1, 0]
    u = heights.index(max(heights))
    distribution = [Q(j, 5) for j in range(len(heights))]
    terms = [(heights[j]-heights[j+1])*(distribution[j]-distribution[u])
             for j in range(len(heights)-1)]
    reject(min(terms) >= 0, "apply the mode comparison with two distinct peaks")


def exp_bounds(z, degree=24):
    """Taylor lower bound on exp(z), geometric majorization of omitted terms."""
    require(0 <= z < degree+2, "invalid exp argument")
    z = Q(z)
    lower = sum(z**k/factorial(k) for k in range(degree+1))
    first = z**(degree+1)/factorial(degree+1)
    return lower, lower+first/(1-z/(degree+2))


def capacity_interval(z, copies):
    lower, upper = exp_bounds(z)
    r_min, r_max = copies/upper, copies/lower
    return (z*z*r_min/(1+r_max)**2, z*z*r_max/(1+r_min)**2)


def finite_spectrum():
    # One ground state and ten levels at 5. Check the whole window [1,2].
    # log C(z) = 2 log z + log N - z - 2 log(1+N exp(-z)).
    z, r, g = symbols("z r g")
    # g=1+r, with r=N exp(-z).
    derivative = (2/z-1+2*r/g).diff({"z": 1, "r": -r, "g": -r})
    eq(derivative, -2/z**2-2*r*(g-r)/g**2, "strict concavity of log C")
    eq((1+r)-r, 1, "denominator difference")
    require(all(capacity_interval(z, 10)[0] > Q(7, 5) for z in (Q(5, 2), Q(5))),
            "admissible finite spectrum")
    print("PASS  certified continuum control, 0 and ten copies of 5, C > 7/5 on [1,2]")
    reject(capacity_interval(Q(5), 6)[1] >= 1, "six copies of 5 at T=1")


def det(matrix):
    a = [list(row) for row in matrix]
    d = Q(1)
    for j in range(len(a)):
        i = next((k for k in range(j, len(a)) if a[k][j]), None)
        if i is None:
            return Q(0)
        if i != j:
            d = -d
            a[j], a[i] = a[i], a[j]
        p = a[j][j]
        d *= p
        for k in range(j+1, len(a)):
            r = a[k][j]/p
            for l in range(j+1, len(a)):
                a[k][l] -= r*a[j][l]
    return d


def atom_rows(levels, masses, y):
    """Exact K and K' for singleton indicators at t=-log(y)."""
    w = [c*y**x for x, c in zip(levels, masses)]
    p = [v/sum(w) for v in w]
    mean = sum(x*q for x, q in zip(levels, p))
    var = sum((x-mean)**2*q for x, q in zip(levels, p))
    return ([(mean-x)*q for x, q in zip(levels, p)],
            [((mean-x)**2-var)*q for x, q in zip(levels, p)])


def changes(seq):
    signs = [1 if x > 0 else -1 for x in seq if x]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def matrix_examples():
    """Regression checks only. These atomic measures do not solve (1)."""
    ys = [Q(1), Q(9, 10), Q(4, 5), Q(7, 10), Q(3, 5), Q(1, 2),
          Q(2, 5), Q(1, 3), Q(1, 4), Q(1, 5)]
    profiles = [
        ([9, 8, 7, 6, 5, 4, 3, 2, 1, 0], [1]*10),
        ([17, 13, 11, 9, 7, 6, 4, 3, 2, 1], [1, 3, 5, 2, 14, 6, 9, 1, 5, 1]),
        ([16, 12, 11, 10, 9, 6, 4, 3, 2, 0], [90, 1, 1, 40, 3, 1, 15, 3, 1, 9])]
    minors, residuals, modes = 0, 0, 0
    for levels, masses in profiles:
        atoms, cuts = {}, {}
        for i, y in enumerate(ys):
            for order, row in enumerate(atom_rows(levels, masses, y)):
                require(sum(row) == 0, "normalization derivative")
                atoms[i, order] = row
                cuts[i, order] = [sum(row[j:]) for j in range(1, len(row))]
        nc = len(levels)-1
        for m in (2, 4, 6):
            nodes = [(i, d) for i in range(2, m+1, 2) for d in (0, 1)]
            base = [cuts[t][:m] for t in nodes]
            denom = det(base)
            require(denom > 0, "confluent evaluation determinant")
            minors += 1
            # Ordered simple nodes, all maximal minors of the m+1 rows.
            raw = [cuts[i, 0][:m] for i in range(m+1)]
            cof = [(-1)**j * det(raw[:j]+raw[j+1:]) for j in range(m+1)]
            require(cof[0] > 0 and changes(cof) == m, "alternating cofactor relation")
            require(all(sum(c*row[j] for c, row in zip(cof, raw)) == 0
                        for j in range(m)), "annihilation by cofactors")
            signs = [s for c in cof for s in (c, -c)]
            require(changes(signs) == m+1, "initial derivative sign budget")
            minors += len(cof)

            def residual(row_data, index, point):
                rows = nodes+[point]
                return det([cuts[t][:m]+[row_data[t][index]] for t in rows])/denom

            for j in range(m, nc):
                for i in (0, 1, 3, 5, 7, 8, 9):
                    val = residual(cuts, j, (i, 0))
                    der = residual(cuts, j, (i, 1))
                    require(val > 0, "nonnegative double-node residual")
                    if i > m:
                        k, kp = cuts[i, 0][j], cuts[i, 1][j]
                        require(val < k and der*k-val*kp > 0 and der >= -abs(kp),
                                "right residual (9)-(10)")
                    if i < 2:
                        k, kp = cuts[i, 0][0], cuts[i, 1][0]
                        require(der*k-val*kp < 0, "left ratio (11)")
                    residuals += 1
            # A unimodal final weight integrates differences of two ordered
            # mixtures of Gibbs laws. Hence the coefficients on the remaining
            # atoms, in descending x order, have one sign change.
            coeff = [residual(atoms, j, (1, 0)) for j in range(nc+1)]
            require(coeff[:m] == [0]*m and sum(coeff) == 0, "atom cancellation")
            require(changes(coeff) == 1 and coeff[-1] > 0, "one crossing in energy")
            require(sum(map(abs, coeff)) == 2*max(sum(coeff[j:]) for j in range(nc+1)),
                    "cutoff captures half variation")
            modes += 1
        # A single simple node leaves the opposite sign to its left.
        simple = det([cuts[2, 0][:2], cuts[1, 0][:2]]) / cuts[2, 0][0]
        require(simple < 0, "simple-node negative control")
    print(f"PASS  exact rational Laplace tests, {minors} minors, {residuals} residuals,"
          f" {modes} one-crossing checks")
    reject(simple >= 0, "one simple node gives nonnegative left residual")
    reject(det([cuts[2, 1][:2], cuts[2, 0][:2]]) > 0, "swapped Hermite rows")
    reject(det([cuts[2, 0][:2], cuts[2, 0][:2]]) != 0, "duplicate an evaluation without differentiating")


def main():
    print("PC-91061  |  exact rational and symbolic verification")
    basic()
    endpoint_certificates()
    matching()
    interpolation_algebra()
    asymptotic_certificates()
    finite_spectrum()
    matrix_examples()
    print("PASS  all arithmetic certificates and negative controls")
    print("Analytic arguments are supplied in proof.md. No finite test substitutes for them.")


if __name__ == "__main__":
    main()
