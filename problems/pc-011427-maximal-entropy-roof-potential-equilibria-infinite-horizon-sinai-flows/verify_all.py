"""Exact, offline calculation checks for PC-11427. No numerical integration."""
from fractions import Fraction as F
from itertools import product


class Failure(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Failure(tag)


# Sparse integer polynomials. A key is a sorted tuple of variable names,
# with repeated names encoding powers. No numerical identity sampling.
class Poly(dict):
    @staticmethod
    def wrap(x):
        if isinstance(x, Poly):
            return x
        return Poly({(): x}) if x else Poly()

    def __add__(self, other):
        out = Poly(self)
        for k, v in self.wrap(other).items():
            out[k] = out.get(k, 0) + v
            if not out[k]:
                del out[k]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = Poly()
        for a, v in self.items():
            for b, w in self.wrap(other).items():
                k = tuple(sorted(a+b))
                out[k] = out.get(k, 0) + v*w
                if not out[k]:
                    del out[k]
        return out

    __rmul__ = __mul__

    def diff(self, name):
        out = Poly()
        for k, v in self.items():
            if name in k:
                a = list(k)
                a.remove(name)
                out[tuple(a)] = v*k.count(name)
        return out


def variables(names):
    return [Poly({(k,): 1}) for k in names.split()]


def differential(change=0, factor=2):
    x, y, c, h, t, u = variables("k0 k1 c0 c1 tau slope")
    # M = -cos(phi_1) DT
    a, b = t*x+c, t
    f, g = t*x*y+y*c+x*h+change, t*y+h
    check(a*g-b*f == c*h, "flux determinant")
    # reversed flight, conjugated by angle reflection, is the inverse
    p, q, r, s = t*y+h, -t, -(t*x*y+x*h+y*c), t*x+c
    check((p*a+q*f, p*b+q*g, r*a+s*f, r*b+s*g)
          == (c*h, Poly(), Poly(), c*h), "reversal")
    den, num = a+b*u, f+g*u
    check(num-y*den == h*(u+x), "cone slope")
    check(num+y*den == h*(u+x)+factor*y*(t*(u+x)+c),
          "length Jacobian")
    check(num.diff("slope")*den-num*den.diff("slope") == h*c,
          "slope derivative")
    # Quantitative buffers in the expansion and upper slope bounds.
    check(num+y*den-(h+2*t*y)*(u+x) == 2*y*c, "expansion")
    check(den-t*(x+u) == c, "slope denominator")


def distortion():
    # Test the telescoping bound on the slope multipliers, including
    # instances in which a single multiplier exceeds one.
    b = F(1, 10)  # lower bound on 2*a*tau
    cases = 0
    big = False
    for cs in product((F(1), F(1, 10), F(1, 100)), repeat=6):
        acc = F(1)
        for i, (x, y) in enumerate(zip(cs, cs[1:])):
            term = x*y/(b+x)**2
            big |= term > 1
            acc *= term
            check(acc <= 1/(b*b*(1+b)**(2*i)), "slope telescope")
        cases += 1
    check(big, "one-step counterexample")
    return cases


def norm2(x):
    return sum(v*v for v in x)


def distance2(p, a, b):
    v = tuple(y-x for x, y in zip(a, b))
    w = tuple(y-x for x, y in zip(a, p))
    if not norm2(v):
        return norm2(w)
    q = F(sum(x*y for x, y in zip(w, v)), norm2(v))
    q = min(1, max(0, q))
    return norm2(tuple(x-q*y for x, y in zip(w, v)))


RADIUS = F(1, 10)
STEPS = ((1, 0), (-1, 0), (0, 1), (0, -1))
ZERO = (0, 0)


def geometry(radius=RADIUS, repeat=False, missing=False):
    check(0 < 2*radius < 1, "corridor width")
    allowed = []
    corners = []
    adjacent = []
    for a in STEPS:
        check(norm2(a) == 1, "unit edge")
        # Outside this box one coordinate differs from the whole unit
        # segment by >= 2. Check all remaining non-endpoint centers.
        for p in product(range(-2, 3), repeat=2):
            if p not in (ZERO, a):
                adjacent.append(distance2(p, ZERO, a))
        row = []
        for b in STEPS:
            if a == b and not repeat:
                continue
            if missing and (a, b) == (STEPS[0], STEPS[2]):
                continue
            d2 = distance2(ZERO, tuple(-v for v in a), b)
            check(d2 > (2*radius)**2, "middle disk clearance")
            corners.append(d2)
            row.append(b)
        allowed.append(row)
    check(min(adjacent) == 1 and min(adjacent) > (2*radius)**2,
          "edge clearance")
    check(all(len(row) == 3 for row in allowed), "outdegree")
    check(all(sum(a in row for row in allowed) == 3 for a in STEPS),
          "stationarity")
    check(corners.count(1) == 4 and corners.count(F(1, 2)) == 8,
          "turn classes")
    return min(adjacent), min(corners), len(corners)


def gap(radius=RADIUS, claimed=F(4, 5), branches=3):
    check(claimed == 1-2*radius, "minimum flight")
    # log(branches) * claimed > log(2), via integer comparison.
    lhs, rhs = branches**claimed.numerator, 2**claimed.denominator
    check(lhs > rhs, "strict entropy gap")
    return lhs, rhs


def corridor(shift=0):
    # Symbolic source and target equations after clearing 1+m^2.
    m, x, r = variables("m j r")
    den = 1+m*m
    u = 2*r*m + shift
    y = r*den-m*u
    check(u*u+y*y == r*r*den*den, "other source root")
    # At j+u/den the vertical offset from the upper center is -y/den
    # modulo the constraint j*m+2*r-1=0.
    check((r-1)*den+m*(x*den+u)+y == (x*m+2*r-1)*den, "line entry")
    check((r+m)*(r+m)-r*r*den == 2*r*m+(1-r*r)*m*m,
          "nearest repeat")
    # Rational line parameters, squared distances and signed transversality.
    lengths = (2, 3, 5, 8, 13, 21, 55, 144, 1000, 10**9)
    for j in lengths:
        r = RADIUS
        m = (1-2*r)/j
        u = 2*r*m/(1+m*m)
        check(0 < u < r and j > 0, "positive segment")
        dx, dy = 0, r
        check(dx*dx + dy*dy == r*r and dx+dy*m > 0, "source normal")
        dx, dy = 0, r+j*m-1
        check(dx*dx + dy*dy == r*r and dx+dy*m < 0, "target normal")
        check((r+m)**2 > r*r*(1+m*m), "row clearance")
        check(j*j*(1+m*m) > j*j, "flight growth")
    return len(lengths)


def sums(strip_power=2):
    # Dyadic tail test. For j in [16^q,16^(q+1)), i>=2^q,
    # sum i^-2 <= 2/2^q by integral comparison. Also check the
    # power sign in the general dyadic majorant for sum i^-p.
    check(strip_power > 1, "strip summability")
    for q in range(1, 11):
        h = 2**q
        partial = sum(F(1, i**strip_power) for i in range(h, 2*h))
        check(partial + F(1, 2*h-1) <= F(2, h), "strip bound")
        # j^-1 sum over this range <= 15 by comparing with its first term
        check(F(16**(q+1)-16**q, 16**q)*F(2, h) == F(30, 2**q),
              "dyadic weight")
    # Finite contractions with a geometric residual in Section 6.
    for gamma in (F(1, 2), F(9, 10), F(99, 100)):
        for n in (1, 10, 100):
            check((1-gamma)*sum(gamma**i for i in range(n))
                  + gamma**n == 1, "last long prefix")


def main():
    differential()
    print("PASS  differential, reversal, cone and Jacobian polynomial identities")
    print("PASS  slope product bound on", distortion(), "exact cosine lists")
    edge, turn, count = geometry()
    print("PASS  disk chain:", count, "turns, squared clearances", edge, turn)
    a, b = gap()
    print("PASS  entropy inequality: 3^4 =", a, "> 2^5 =", b)
    print("PASS  corridor identities and", corridor(), "transverse flights")
    sums()
    print("PASS  strip tails and last-long-prefix contraction checks")
    corruptions = [
        (differential, {"change": 1}, "flux determinant"),
        (differential, {"factor": 1}, "length Jacobian"),
        (geometry, {"radius": F(1, 2)}, "corridor width"),
        (geometry, {"radius": F(2, 5)}, "middle disk clearance"),
        (geometry, {"repeat": True}, "middle disk clearance"),
        (geometry, {"missing": True}, "outdegree"),
        (gap, {"claimed": F(9, 10)}, "minimum flight"),
        (gap, {"branches": 2}, "strict entropy gap"),
        (corridor, {"shift": 1}, "other source root"),
        (sums, {"strip_power": 1}, "strip summability"),
    ]
    for i, (func, args, expected) in enumerate(corruptions, 1):
        try:
            func(**args)
        except Failure as exc:
            check(str(exc) == expected, "unexpected rejection reason")
            print("REJECT %02d" % i, func.__name__, str(args), "-", expected)
        else:
            raise Failure("mutation survived: " + expected)
    print("PASS  all checks;", len(corruptions), "negative controls rejected")
    print("Scope: exact calculation checks only. Analytic proof requires review.")


if __name__ == "__main__":
    main()
