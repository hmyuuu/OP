"""Exact finite verification for the short-window law, PC-7500.

No input files, imports outside the standard library, floats or external processes.
Mathematical estimates and the cited geometric model remain in proof.md.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial


class Rejected(Exception):
    """An explicit mathematical check failed."""


def check(ok, name):
    if not ok:
        raise Rejected(name)


# Elements a+b*tau of Z[tau] in the basis 1,tau.
Z, ONE, TAU = (0, 0), (1, 0), (0, 1)


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def times(x, y):
    a, b = x
    c, d = y
    return a*c + b*d, a*d + b*c + b*d


def mul(k, x):
    return k*x[0], k*x[1]


def conjugate(x):
    a, b = x
    return a+b, -b


def gsum(seq):
    a = Z
    for b in seq:
        a = plus(a, b)
    return a


def positive(x):
    # Sign of 2a+b+b*sqrt(5), with comparisons only after sign separation.
    a, b = x
    c = 2*a + b
    if b == 0:
        return c > 0
    if b > 0:
        return c >= 0 or 5*b*b > c*c
    return c > 0 and c*c > 5*b*b


def sub(u, v):
    return tuple(x-y for x, y in zip(u, v))


E = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
BASIS = tuple(sub(E[i], E[4]) for i in range(4))
ZERO5 = (0,)*5


def inflate(v, offset=1):
    return tuple(offset*v[j]+v[(j+1) % 5]+v[j-1] for j in range(5))


def sine_rows():
    # sin(k theta)/sin(theta), by the Chebyshev recurrence.
    pairs = []
    for twice_cos in ((-1, 1), (0, -1)):
        row = [Z, ONE]
        while len(row) < 7:
            row.append(plus(times(twice_cos, row[-1]), mul(-1, row[-2])))
        check(row[5:] == [Z, ONE], "period five")
        pairs.append(row[:5])
    return pairs


SINE, STAR_SINE = sine_rows()


def det(u, v, internal=False):
    row = STAR_SINE if internal else SINE
    return gsum(mul(a*b, row[(j-i) % 5]) for i, a in enumerate(u)
                for j, b in enumerate(v) if a*b)


def check_unit(offset=1):
    check(times(TAU, conjugate(TAU)) == (-1, 0), "unit norm")
    check(SINE == [Z, ONE, (-1, 1), (1, -1), (-1, 0)], "sine expansion")
    check(STAR_SINE == list(map(conjugate, SINE)), "sine conjugacy")
    # Normalized projection on the complex basis 1, exp(i theta).
    def proj(v, star):
        return det(v, E[1], star), det(E[0], v, star)
    for v in BASIS:
        w = inflate(v, offset)
        check(sum(w) == 0 and inflate(w, 0) == v, "inverse on A4")
        for star in (False, True):
            factor = conjugate(TAU) if star else TAU
            check(proj(w, star) == tuple(times(factor, x) for x in proj(v, star)),
                  "unit action")
    # Four-coordinate determinant, using first four integer components.
    a = [inflate(v, offset)[:4] for v in BASIS]
    check(abs(determinant(a)) == 1, "unimodularity")
    # Combined physical and internal Euclidean Gram matrix multiplied by 2.
    # Both cosine rows are 2*cos(2*pi*k/5) or its companion.
    cos = [(2, 0), (-1, 1), (0, -1), (0, -1), (-1, 1)]
    gram = []
    for v in BASIS:
        row = []
        for w in BASIS:
            x = gsum(mul(a*b, cos[(i-j) % 5]) for i, a in enumerate(v)
                     for j, b in enumerate(w))
            entry = plus(x, conjugate(x))
            check(entry == (5*sum(a*b for a, b in zip(v, w)), 0), "Gram")
            row.append(entry[0])
        gram.append(row)
    check(determinant(gram) == 3125, "full lattice")


def determinant(a):
    if not a:
        return 1
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]))


def signatures():
    # Five slots with two free signs, two equal signs and one opposite sign.
    return [s for s in product((-1, 0, 1), repeat=5)
            if s.count(0) == 2 and abs(sum(s)) == 1]


def faces(sigs, wrong_plane=False):
    check(len(sigs) == len(set(sigs)) == 60, "face census")
    roots = {sub(u, v) for u in E for v in E if u != v}
    seen, pairs = set(), 0
    for sig in sigs:
        sign = sum(sig)
        i, j = [a for a, x in enumerate(sig) if x == sign]
        k, = [a for a, x in enumerate(sig) if x == -sign]
        l, m = [a for a, x in enumerate(sig) if x == 0]
        check(det(E[l], E[m]) != Z, "physical rhombus rank")
        u, v = (tuple(sign*c for c in sub(E[a], E[k])) for a in (i, j))
        check(det(u, v, True) != Z, "internal triangle rank")
        for a, b in combinations([ZERO5, u, v], 2):
            d = sub(a, b)
            check(d in roots, "side direction")
            seen.add(d)
            for z in BASIS:
                level = det(d, z)
                companion = det(d, z, not wrong_plane)
                check(conjugate(level) == companion, "level conjugacy")
                c, e = level
                check(times(level, companion) == (c*c+c*e-e*e, 0), "level norm")
                pairs += 1
    check(seen == roots and pairs == 720, "side coverage")
    return len(seen), pairs


def geometry_constants(radius=26, levels=41):
    check(positive((radius, -16)), "rounding radius")
    # 4*sin(theta)^2 = 4-(2*cos(theta))^2.
    for twice_cos, lower in (((-1, 1), Q(4, 5)), ((0, -1), Q(1, 2))):
        sine_sq4 = plus((4, 0), mul(-1, times(twice_cos, twice_cos)))
        check(positive(plus(sine_sq4, (-4*lower**2, 0))), "sine bound")
    # The two diameters after dividing by R and h. R*h=1.
    widths = [4/Q(4, 5), 4/Q(1, 2)]
    check(1 + widths[0]*widths[1] <= levels, "line packing")
    check(60*3*levels == 7380, "total lines")
    check(Q(2*radius, 104) <= Q(1, 2), "absorption")


# Exact commutative polynomial identities. Monomials are sorted strings.
class Poly(dict):
    @staticmethod
    def of(n):
        return n if isinstance(n, Poly) else Poly({"": Q(n)}) if n else Poly()

    def __add__(self, other):
        out = Poly(self)
        for k, v in Poly.of(other).items():
            out[k] = out.get(k, 0)+v
            if not out[k]:
                del out[k]
        return out

    __radd__ = __add__

    def __mul__(self, other):
        out = Poly()
        for x, a in self.items():
            for y, b in Poly.of(other).items():
                out = out + Poly({"".join(sorted(x+y)): a*b})
        return out

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self + (-Poly.of(other))

    def __rsub__(self, other):
        return Poly.of(other) - self


def symbols(names):
    return (Poly({s: Q(1)}) for s in names)


def algebra(cutoff_sign=-1, mass=2, resolvent_sign=-1):
    u, v, x, y, a, b, d = symbols("uvxyabd")
    check(not ((u-v)*(x*x*u-y*y*v) -
               ((x*u-y*v)*(x*u-y*v)+cutoff_sign*(x-y)*(x-y)*u*v)),
          "cutoff identity")
    # Real and imaginary parts obey the same cutoff identity.
    check(not (x*v-y*u-((x-y)*v+y*(v-u))), "oriented edge")
    # R_t=(1+x)^-1 and R_s=(1+dx)^-1. Clear both denominators.
    check(not (1+d*x+resolvent_sign*(1-d)-d*(1+x)), "scale identity")
    # (15) -> (16), multiplying through by d*u*v.
    error = u*(1-(1-d)*v)-d*v
    check(not (error+d*v*(1-u)-u*(1-v)), "reciprocal recursion")
    # Recursion on g, with denominator cleared, and its Lipschitz identity.
    check(not (4*(1+x)-3-(1+4*x)), "doubling of frequency")
    check(not (u*(4-3*v)-v*(4-3*u)-4*(u-v)), "scale Lipschitz identity")
    # Average covariance term after centering two factors.
    check(not ((u+x)*(v+y)-u*v-x*v-u*y-x*y), "centering")
    # H/t^2=x, B=b, z^-1=2+d. All expressions affine in x and b.
    check(not ((2+d)*b-(x+1+mass*(b-1))-(1-x+d*b)), "counting mass")
    # Difference (1/z-1)-1 for z=1/2+x, multiplied by z.
    check(not (1-2*(Q(1, 2)+x)+2*x), "ellipse area error")


def interpolation():
    # Certify all 4*8 moment equations at nodes 0,...,7.
    vand = [[Q(i)**j for j in range(8)] for i in range(8)]
    inv = inverse(vand)
    for j in range(4):
        weights = [factorial(j)*x for x in inv[j]]
        for degree in range(8):
            moment = sum(w*Q(i)**degree for i, w in enumerate(weights))
            check(moment == factorial(j)*int(degree == j), "Taylor moments")


def rate_checks(divisor=8, p=Q(9, 8)):
    # The interpolation step is t^(B/4), with B=b or 1.
    # All resulting derivatives of orders 0..3 have at least 5B/4 power
    # before the log loss in the second application.
    check(8*Q(1, 4) == 2, "interpolation order")
    check(1 < p < min(2-j*Q(1, 4) for j in range(4)), "third derivative gain")
    check(4*Q(1, 2)**2 == 1 and 4*Q(1, 2)**3 == Q(1, 2), "derivative scaling")
    # After dividing margins by b, check both endpoints of affine ranges.
    for b in (Q(0), Q(1, 2)):
        check(1-(2+b)/divisor > Q(1, divisor), "scale margin")
        eta = b/divisor
        check(1-eta > 0 and b < 1, "scale direction")
        check(1-eta/8-Q(2, 8) > 0, "harmonic approximation margin")
    # t^2 from planar area and t from the threshold shift.
    check(Q(2+1, 2) == Q(3, 2), "energy exponent")


class Interval:
    """Closed rational intervals with no rounding."""
    def __init__(self, lo, hi=None):
        self.lo, self.hi = Q(lo), Q(hi if hi is not None else lo)
        check(self.lo <= self.hi, "ordered interval")

    def __add__(self, other):
        other = box(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        other = box(other)
        p = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(p), max(p))

    __rmul__ = __mul__

    def reciprocal(self):
        check(self.lo > 0, "strictly positive denominator")
        return Interval(1/self.hi, 1/self.lo)


def box(v):
    return v if isinstance(v, Interval) else Interval(v)


def thresholds(shift=Q(1, 8), schur_cut=Q(1, 8)):
    # For small t take |C_M*t|<=shift in (26). The limiting ellipse
    # changes by a relative factor 1 + O(C_M*t).
    z = Interval(Q(1, 2)) + Interval(-shift, shift)
    check(z.lo > Q(1, 3) and z.hi < Q(2, 3), "threshold domain")
    check((z-schur_cut).lo > 0, "high block")
    check((2*z.reciprocal()).hi < 6, "ellipse error")
    # Bound F(v)=(v/(4-3v)) Lipschitz constant and the reciprocal
    # in (16) on the small ball.
    den = 4-3*Interval(0, 1)
    check((4*(den*den).reciprocal()).hi == 4, "doubling Lipschitz bound")
    small = Interval(Q(1, 2), 1)
    d = Interval(Q(1, 4), 1)
    check((d*small*small).reciprocal().hi == 16, "reciprocal bound")


# Rational matrix tests of (26)-(27). These are stress tests, not spectral
# approximants. No commutativity of H and B is used in the transformation.
def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(r, c)) for c in bt] for r in a]


def lin(*terms):
    return [[sum(factor*a[i][j] for factor, a in terms)
             for j in range(len(terms[0][1][0]))]
            for i in range(len(terms[0][1]))]


def identity(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def inverse(a):
    n = len(a)
    aug = [list(row)+col for row, col in zip(a, identity(n))]
    for i in range(n):
        pivot = next((k for k in range(i, n) if aug[k][i]), None)
        check(pivot is not None, "nonsingular block")
        aug[i], aug[pivot] = aug[pivot], aug[i]
        aug[i] = [v/aug[i][i] for v in aug[i]]
        for k in range(n):
            if k != i:
                aug[k] = [x-aug[k][i]*y for x, y in zip(aug[k], aug[i])]
    result = [row[n:] for row in aug]
    check(matmul(a, result) == identity(n), "inverse certificate")
    return result


def inertia(a):
    """Return positive, negative and null dimensions by exact congruences."""
    check(a == transpose(a), "symmetric test")
    if not a:
        return (0, 0, 0)
    n = len(a)
    p = next((i for i in range(n) if a[i][i]), None)
    if p is None:
        pair = next(((i, j) for i, j in combinations(range(n), 2) if a[i][j]), None)
        if pair is None:
            return (0, 0, n)
        i, j = pair
        change = identity(n)
        change[i][j] = Q(1)
        return inertia(matmul(matmul(change, a), transpose(change)))
    v = a[p][p]
    keep = [i for i in range(n) if i != p]
    rest = [[a[i][j]-a[i][p]*a[p][j]/v for j in keep] for i in keep]
    plus_n, minus_n, null = inertia(rest)
    return plus_n+(v > 0), minus_n+(v < 0), null


def test_matrices(mass=2):
    check(inertia([[Q(0), Q(1)], [Q(1), Q(0)]]) == (1, 1, 0), "zero pivot")
    count = ties = 0
    for n in (3, 4, 5, 6):
        h = [[Q(0)]*n for _ in range(n)]
        for i in range(n-1):
            h[i][i] += 1
            h[i+1][i+1] += 1
            h[i][i+1] -= 1
            h[i+1][i] -= 1
        unit = identity(n)
        # Rectangular inclusion makes the nullspace on the output nontrivial.
        j = identity(n)+[[Q(0)]*n]
        for i in range(n):
            j[i][i] += Q((-1)**i*(i+1), 1000)
        j[n][0] = Q(1, 20)
        b = matmul(transpose(j), j)
        check(matmul(h, b) != matmul(b, h), "noncommuting test")
        for energy in (Q(1, 3), Q(1), Q(2), Q(3), Q(4)):
            x = lin((1/energy, h))
            q = lin((1, x), (mass, b), (1-mass, unit))
            check(inertia(q) == (n, 0, 0), "coercivity test")
            y = matmul(matmul(j, inverse(q)), transpose(j))
            for d in (Q(-1, 4), Q(0), Q(1, 4)):
                z = 1/(2+d)
                left = lin((1, y), (-z, identity(n+1)))
                right = lin((1, unit), (-1, x), (d, b))
                ip, im, iz = inertia(right)
                check(inertia(left) == (ip, im+1, iz), "threshold inertia")
                ties += int(iz > 0)
                count += 1
                # Explicit triangular Schur congruence on the last coordinate.
                check(left[-1][-1] < 0, "negative complementary block")
                change = identity(n+1)
                for i in range(n):
                    change[i][-1] = -left[i][-1]/left[-1][-1]
                out = matmul(matmul(change, left), transpose(change))
                check(all(not row[-1] for row in out[:-1]), "Schur decoupling")
                low = [row[:-1] for row in out[:-1]]
                check(inertia(low) == (ip, im, iz), "Schur inertia")
    check(count == 60 and ties > 0, "tie coverage")
    return count, ties


def main():
    print("PC-7500 | exact finite checks for the lower spectral edge")
    check_unit()
    print("PASS  A4 full rank, golden unit and inverse, both projections")
    sigs = signatures()
    roots, pairs = faces(sigs)
    print(f"PASS  {len(sigs)} signed faces, {roots} oriented roots, {pairs} level checks")
    geometry_constants()
    print("PASS  return radius 26/h, at most 41 levels per side, 7380 before thickening")
    algebra()
    interpolation()
    rate_checks()
    thresholds()
    print("PASS  polynomial identities, 32 interpolation moments, exponent and interval bounds")
    count, ties = test_matrices()
    print(f"PASS  {count} exact inertia and Schur tests, including {ties} threshold ties")
    controls = [
        ("changed inflation", "inverse on A4", lambda: check_unit(2)),
        ("missing face", "face census", lambda: faces(sigs[:-1])),
        ("wrong internal plane", "level conjugacy", lambda: faces(sigs, True)),
        ("radius 25", "rounding radius", lambda: geometry_constants(radius=25)),
        ("only 40 levels", "line packing", lambda: geometry_constants(levels=40)),
        ("wrong cutoff sign", "cutoff identity", lambda: algebra(cutoff_sign=1)),
        ("reversed resolvent sign", "scale identity", lambda: algebra(resolvent_sign=1)),
        ("excessive scale change", "scale margin", lambda: rate_checks(2)),
        ("no third derivative gain", "third derivative gain", lambda: rate_checks(p=1)),
        ("excessive threshold shift", "threshold domain", lambda: thresholds(shift=Q(1, 4))),
        ("closed high block gap", "high block", lambda: thresholds(schur_cut=Q(1, 2))),
        ("uncorrected mass", "counting mass", lambda: algebra(mass=0)),
        ("wrong matrix mass", "threshold inertia", lambda: test_matrices(mass=1)),
    ]
    for name, reason, run in controls:
        try:
            run()
        except Rejected as err:
            check(str(err) == reason, "unexpected failure: "+name)
            print(f"REJECT  {name} [{reason}]")
        else:
            raise Rejected("negative control passed: "+name)
    print(f"PASS  all {len(controls)} negative controls rejected for their specified reasons")
    print("Finite verification complete. Analytic estimates and hull arguments are in proof.md.")


if __name__ == "__main__":
    main()
