"""Exact finite certificates for the partial result on PC-7501.

Uses only integer/rational arithmetic. No inputs, threads, network, or generated
data files. The analytic arguments and geometric inputs are in proof.md.
"""

from fractions import Fraction as Q
from itertools import combinations
from math import comb


class Rejected(Exception):
    pass


def require(test, name):
    if not test:
        raise Rejected(name)


class Poly:
    """Sparse commuting polynomials over Q[alpha]/(alpha^2+alpha-1).

    Each monomial is a sorted tuple of one-letter variable names. '@' is
    alpha. After reduction the exponent of '@' is either zero or one.
    """

    def __init__(self, data):
        if isinstance(data, str):
            data = {(data,): Q(1)}
        elif not isinstance(data, dict):
            data = {(): Q(data)}
        self.d = {key: c for key, c in data.items() if c}

    @staticmethod
    def lift(other):
        return other if isinstance(other, Poly) else Poly(other)

    def __add__(self, other):
        d = self.d.copy()
        for key, c in self.lift(other).d.items():
            d[key] = d.get(key, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-self.lift(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d = {}
        for key, c in self.d.items():
            for key2, c2 in self.lift(other).d.items():
                k = tuple(sorted(key + key2))
                if k[:2] == ("@", "@"):
                    d[k[2:]] = d.get(k[2:], 0) + c * c2
                    d[k[1:]] = d.get(k[1:], 0) - c * c2
                else:
                    d[k] = d.get(k, 0) + c * c2
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        require(type(exponent) is int and exponent >= 0, "polynomial power")
        ans = Poly(1)
        for _ in range(exponent):
            ans = ans * self
        return ans

    def __eq__(self, other):
        return self.d == self.lift(other).d


def symbols(names):
    return tuple(Poly(c) for c in names)


def det(x, y):
    return x[0]*y[1] - x[1]*y[0]


def pentagrid(wrong=0):
    a, u, v, p, n, x, y = symbols("@uvpnxy")
    zero, one = Poly(0), Poly(1)
    # Rows in the (v0,v1) basis. Reconstruct the cycle by recurrence.
    rows = [(one, zero), (zero, one)]
    for _ in range(5):
        rows.append(tuple(a*j-i for i, j in zip(rows[-2], rows[-1])))
    require(rows[5:] == rows[:2], "pentagon closure")
    rows = rows[:5]
    require([s*u+t*v for s, t in rows[2:]] ==
            [-u+a*v, -a*(u+v), a*u+(-1+wrong)*v], "grid linear forms")
    # Tight frame as a matrix identity in a nonorthogonal basis.
    gram = ((one, a*Q(1, 2)), (a*Q(1, 2), one))
    for i in range(2):
        require(sum(row[i] for row in rows) == 0, "zero vector sum")
        for j in range(2):
            val = sum(row[i]*sum(row[k]*gram[k][j] for k in range(2))
                      for row in rows)
            require(val == Q(5, 2)*(i == j), "frame constant")
    # All ten triple-incidence conditions have a nonzero phase coefficient.
    shift = [zero, zero, x, -x-y, y]
    for i, j, k in combinations(range(5), 3):
        terms = [(i, j, k), (j, k, i), (k, i, j)]
        require(all(det(rows[s], rows[t]) != 0 for s, t, _ in terms),
                "parallel grid lines")
        require(sum(det(rows[s], rows[t])*shift[b] for s, t, b in terms)
                != 0, "identically singular triple")
    # General norm and conjugate. n stands for the integer L times a.
    norm = (n*a-p)*(n*(-1-a)-p)
    require(norm == p**2+n*p-n**2, "quadratic norm")
    require(4*norm == (2*p+n)**2-5*n**2, "norm discriminant")
    require(all(i*i % 5 != 0 for i in range(1, 5)), "descent modulo 5")
    # Fibonacci induction on consecutive values u=F_(j-1), v=F_j.
    require((u+v)*a-v == -a*(v*a-u), "Fibonacci step")
    require(a+a**2 == 1 and det((0, 1), (1, 1)) == -1, "Fibonacci mesh")


def local(cutoff_sign=-1, exponent=Q(1, 10), contraction=Q(1, 4)):
    x, y, f, g, u, v, c, e, z = symbols("xyfguvcez")
    for left, right in ((x, y), (u, v)):
        lhs = (left-right)*(f**2*left-g**2*right)
        rhs = (f*left-g*right)**2 + cutoff_sign*(f-g)**2*left*right
        require(lhs == rhs, "edge cutoff identity")
    require(g*y-f*x == f*(y-x)+(g-f)*y, "forward product rule")
    # Weighted dyadic bounds for the polygon multiplier and (7).
    s = Q(1, 4)
    require(0 < s < Q(1, 2), "dyadic multiplier decay")
    # Uniform for 0 < sigma <= 1/4. N=R^exponent, nu=exponent*sigma.
    require(exponent > 0 and 1-2*exponent >= exponent*s and
            (1-3*exponent)/2 >= exponent*s, "truncation rate")
    # Propagate the two coupled inequalities after (11) for arbitrary C>=0.
    k = 2*c+1
    new = c*(e+z)+k*(contraction*e+c*z)
    budget = k*e + c*(1+k)*z
    require(all(t >= 0 for t in (budget-new).d.values()), "affine iteration")
    # The exact two-sided square completion used in (18)-(19).
    require(c*(c*x**2-2*e*x)+e**2 == (c*x-e)**2, "variational loss")


def word_reduce(terms):
    """Reduce noncommuting words. L,H are operators, l,h their inverses.
    F is the scaled cutoff, G its adjoint, and GF=L-H.
    """
    stack = list(terms)
    out = {}
    rules = {"GF": ((1, "L"), (-1, "H"))}
    for pair in ("lL", "Ll", "hH", "Hh"):
        rules[pair] = ((1, ""),)
    while stack:
        sign, word = stack.pop()
        for token, rhs in rules.items():
            if token in word:
                stack.extend((sign*s, word.replace(token, rep, 1))
                             for s, rep in rhs)
                break
        else:
            out[word] = out.get(word, 0) + sign
    return {key: val for key, val in out.items() if val}


def resolvent(inverse_sign=1, correction=-1):
    # Check both products in (16) with no scalar commutation of operators.
    first = [(1, ""), (-1, "FlG")]
    second = [(1, ""), (inverse_sign, "FhG")]
    for left, right in ((first, second), (second, first)):
        terms = [(a*b, u+v) for a, u in left for b, v in right]
        require(word_reduce(terms) == {"": 1}, "penalty inverse")
    require(not word_reduce([(1, "l"), (-1, "h"), (1, "lLh"), (-1, "lHh")]),
            "resolvent difference")
    # Unnormalized denominator p0/r^2, and normalization of the IDS.
    m, b, x, t, w, z = symbols("mbxtwz")
    den = m*(x-1)+b
    require(b*(den-b) == m*b*(x-1), "level curve")
    require((t*m*z)*(4*t) == (2*t)**2*m*z, "per-tile area factor")
    # Clear the denominator of each nonsingular row of the trial vector.
    require((w-1)*z+(w-1)*correction*z == 0, "column cancellation")
    # For a distance d>0 and residual eps, eps*(1+C*r^2/d)>=1.
    # The inversion cost is bounded by 2 when eps <= 1/2.
    require(2*(1-Q(1, 2)) >= 1, "distance conversion")


def angular(transverse_limit=Q(1)):
    # g(phi)=2 cos(phi)+t, with C^1 or C^2 deviation <=1/8.
    # In the small-t regime use |perturbed g|<=1/8. On this set
    # 2|cos| <= t+1/4 and the perturbed derivative exceeds 1.
    eps = Q(1, 8)
    require(4-(transverse_limit+2*eps)**2 > (1+eps)**2,
            "transverse derivative")
    # Otherwise split at |sin|=1/2. Lower bounds on |g'| or |g''|.
    require(1-eps >= Q(3, 4) and 4-1 > (1+eps)**2, "curvature")
    # Packing outside the tangency bin. For radius 2-d, 0<d<=1,
    # and error <=d/2 we have |2 cos|<=2-d/2. Then |2 sin|^2 >=d.
    d, t, x, y = symbols("dtxy")
    require(4-(2-d*Q(1, 2))**2-d == d*(1-d*Q(1, 4)),
            "tangency derivative")
    require((x+t)**2+y**2-(x**2+y**2) == t*(2*x+t),
            "translated circle")


def diagonal(tail=Q(1)):
    # Use exponents of r. Smaller exponents correspond to larger errors.
    # (13) gives a squared low-frequency mass power 'tail'.
    require(0 < tail < 2, "inverse-gradient dyadic decay")
    slope = 1
    primitive = slope+(tail-2)/2
    omitted = slope+tail/2
    error = min(2, omitted, 1+primitive)
    imag_after_orthogonality = min(3, 2+primitive)
    trial_cost = min(2*error, slope+imag_after_orthogonality,
                     1+2*slope, 2+2*primitive)
    dual = min(error, 1+slope+(tail-2)/2, 2+(tail-2)/2, 1+primitive)
    require(trial_cost >= 3 and dual*2 >= 3, "diagonal remainder")
    # Differentiate reciprocal at order one in the relative error scale.
    require(min(trial_cost, 2*dual)-2 >= 1, "reciprocal precision")
    # Exponents in (22)-(23), in dimension two.
    f4 = min(1+Q(1, 2), 2-Q(1, 2), 2+Q(1, 2)-1)
    require(min(1, f4-Q(1, 2)) == 1, "single-row gain")


class Power:
    """Monomial r^a M^b, with rational powers and M a dyadic shell."""

    def __init__(self, a, b):
        self.a, self.b = Q(a), Q(b)

    def __mul__(self, other):
        return Power(self.a+other.a, self.b+other.b)

    def __truediv__(self, other):
        return Power(self.a-other.a, self.b-other.b)

    def __pow__(self, k):
        return Power(self.a*k, self.b*k)

    def at(self, t):
        # Substitute M=r^(-t). For an interval of t check both endpoints.
        return self.a-self.b*t

    def pair(self):
        return self.a, self.b


def shell(width=Q(1, 2), trace_gain=1, peak=Q(7, 4), log_cost=Q(5, 2)):
    r, M = Power(1, 0), Power(0, 1)
    cut = Q(1, 2)
    h = r/M
    # Phase difference (24), divided by the rescaled momentum Jacobian.
    column = (r**trace_gain)*(r**2)*h/(r**2)
    require(column.pair() == (2, -1), "shell mass")
    disc = (r**width)/M
    require((disc/r).at(cut) <= 0 and (disc*M).at(0) > 0,
            "angular threshold")
    for term in (M**2*disc, M*disc**Q(1, 2)):
        # Strictly positive M power buys smallness in kappa.
        require(term.at(cut) >= 0 and term.b > 0, "discarded arcs")
    # Dyadic integration of r^2/d^2 times d^p, p=1 or p=1/2.
    low, middle = [], []
    for p, coefficient in ((Q(1), M), (Q(1, 2), Power(0, 0))):
        require(p-2 < 0, "angular sum")
        low.append(column*r**2*coefficient*disc**(p-2))
        middle.append(column*coefficient*r**p)
    require([x.pair() for x in low] == [(Q(7, 2), 1), (Q(13, 4), cut)],
            "small-shell exponents")
    require([x.pair() for x in middle] == [(3, 0), (Q(5, 2), -1)],
            "middle-shell exponents")
    for terms, start, end in ((low, 0, cut), (middle, cut, 1)):
        for term in terms:
            require(min(term.at(start), term.at(end)) >= 3,
                    "uniform shell estimate")
    require(column.at(1) == 3 and column.b < 0, "last shells")
    # Exact moments S_k=sum_(j>=0) j^k / 2^j by shifting j -> j+1.
    # Thus the infinite logarithmic tail has a finite rational majorant.
    moments = [2]
    for k in range(1, 5):
        moments.append(sum(comb(k, i)*moments[i] for i in range(k)))
    bound = sum(comb(4, i)*moments[i] for i in range(5))
    require(bound == 300, "geometric logarithmic moment")
    log_power = 2*2 + int(any(term.b == 0 for term in middle))
    residual_squared = min(t.at(cut) for t in low+middle)
    y_squared = residual_squared-2
    energy_power = (2+min(residual_squared/2, 1+y_squared/2))/2
    require(peak <= energy_power and log_cost >= Q(log_power, 2),
            "claimed final rate")


def short_intervals(tangent=Q(1, 2), jacobian=2, atom=Q(7, 4)):
    # Check the uniform projection estimate (36) algebraically. Write
    # denominator tolerance K=2(C+1)+1 and d*=K u+t, u=s+v.
    c, s, v, t, d, x, y = symbols("csvtdxy")
    u = s+v
    star = (2*(c+1)+1)*u+t
    margin = star-2*(c+1)*s
    require(all(a >= 0 for a in margin.d.values()), "separated denominator")
    require((d-x)*y-y*d+y*x == 0, "moving correction")
    # For (39), view 'r' here as angular tolerance a, M=a^(-t).
    # t in [0,1/2] uses the product of support and second moment.
    # t in [1/2,1] only uses the second moment. The desired upper
    # bound for the squared first moment is M*a, of exponent 1-t.
    a, M = Power(1, 0), Power(0, 1)
    mass = [M*a, a**tangent]
    support = [M**2*a, M*a**Q(1, 2)]
    for m_term in mass:
        for s_term in support:
            product = m_term*s_term/(M*a)
            require(min(product.at(0), product.at(Q(1, 2))) >= 0,
                    "inner angular moment")
        ratio = m_term/(M*a)
        require(min(ratio.at(Q(1, 2)), ratio.at(1)) >= 0,
                "outer angular moment")
    # Shell contribution to (38) including square root of (21).
    r = Power(1, 0)
    l2 = (r**2/M)**Q(1, 2)
    require((l2*(M*r)**Q(1, 2)).pair() == (Q(3, 2), 0)
            and l2.at(1) == Q(3, 2) and l2.b < 0,
            "first moment shell split")
    # Tail sum with ratio 1/sqrt(2), bounded by the rational 3/4.
    require(Q(1, 2) < Q(3, 4)**2 < 1, "tail contraction")
    # (37) divided by s^2 then integrated above s=r:
    # integral_r^1 s^(-3/2) ds = 2*(r^(-1/2)-1).
    power = Q(1, 2)-2
    require(2*(power+1) == -1, "outer integral")
    annulus = min(2+power+1, Q(3, 2))
    require((annulus+jacobian)/2 >= atom, "short interval remainder")
    # Difference quotient with step sqrt(r) using two derivatives.
    step = Q(1, 2)
    require((min(1-step, step)+2-2)/2 == Q(1, 4),
            "energy derivative loss")


def main():
    print("PC-7501 | exact arithmetic audit of the partial result")
    groups = [
        ("pentagrid, incidence, norm and Fibonacci identities", pentagrid),
        ("cutoff, sampling and affine iteration", local),
        ("two-sided operator inverse and column correction", resolvent),
        ("diagonal variational and local row exponents", diagonal),
        ("angular transversality and tangency bounds", angular),
        ("dyadic shells and infinite logarithmic tail", shell),
        ("short-interval projection and angular moments", short_intervals),
    ]
    for label, check in groups:
        check()
        print("PASS  " + label)
    tests = [
        ("grid linear forms", pentagrid, {"wrong": 1}),
        ("edge cutoff identity", local, {"cutoff_sign": 1}),
        ("truncation rate", local, {"exponent": Q(1, 3)}),
        ("affine iteration", local, {"contraction": Q(3, 4)}),
        ("penalty inverse", resolvent, {"inverse_sign": -1}),
        ("column cancellation", resolvent, {"correction": 1}),
        ("diagonal remainder", diagonal, {"tail": Q(3, 4)}),
        ("transverse derivative", angular, {"transverse_limit": 2}),
        ("shell mass", shell, {"trace_gain": Q(1, 2)}),
        ("discarded arcs", shell, {"width": Q(2, 5)}),
        ("claimed final rate", shell, {"peak": Q(9, 5)}),
        ("claimed final rate", shell, {"log_cost": 2}),
        ("inner angular moment", short_intervals, {"tangent": Q(1, 3)}),
        ("short interval remainder", short_intervals, {"jacobian": 1}),
        ("short interval remainder", short_intervals, {"atom": Q(15, 8)}),
    ]
    for reason, check, changes in tests:
        try:
            check(**changes)
        except Rejected as failure:
            require(str(failure) == reason, "unexpected rejection: " + str(failure))
        else:
            raise Rejected("negative control accepted: " + reason)
        key, value = next(iter(changes.items()))
        print("REJECT  " + key + "=" + str(value) + "  (" + reason + ")")
    print("PASS  %d certificate groups, %d rejected negative controls" %
          (len(groups), len(tests)))
    print("Finite identities and inequalities checked. Analytic proof requires review.")


if __name__ == "__main__":
    main()
