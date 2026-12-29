"""PC-008861. Finite arithmetic checks for proof.md, run without data files.

All calculations use integers and fractions. The geometry tests use exact
development of straight rays on a three-square surface. No floating point
or random sampling, external packages, subprocesses, or network services.
"""

from fractions import Fraction as Q
from itertools import product


def require(ok, label):
    if not ok:
        raise AssertionError(label)


# Sparse formal polynomials with rational coefficients and commuting variables.
# A monomial is the sorted tuple of its variable names.
class Poly:
    def __init__(self, terms):
        self.t = {key: Q(value) for key, value in terms.items() if value}

    @staticmethod
    def cast(p):
        return p if isinstance(p, Poly) else Poly({(): p})

    def __add__(self, other):
        d = dict(self.t)
        for key, val in self.cast(other).t.items():
            d[key] = d.get(key, 0) + val
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.t.items()})

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        d = {}
        for a, v in self.t.items():
            for b, w in self.cast(other).t.items():
                m = tuple(sorted(a + b))
                d[m] = d.get(m, 0) + v * w
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(type(n) is int and n >= 0, "polynomial degree")
        out = Poly.cast(1)
        for _ in range(n):
            out = out * self
        return out

    def __eq__(self, other):
        return self.t == self.cast(other).t

    def derivative(self, variable):
        d = {}
        for key, value in self.t.items():
            if variable in key:
                i = key.index(variable)
                d[key[:i] + key[i + 1:]] = value * key.count(variable)
        return Poly(d)


def variables(names):
    return tuple(Poly({(s,): 1}) for s in names.split())


def cone(mut=""):
    a, b, c, d, x, y, h, xi = variables("a b c d x y h xi")
    # h=(T/t)^2. Homogenize the double angle by |(x,y)|^2.
    xx, xy, yy = h*(a*a+c*c), h*(a*b+c*d), h*(b*b+d*d)
    z1, z2, z3 = (xx-yy)*Q(1, 2), xy, (xx+yy)*Q(1, 2)
    if mut == "cross":
        z2 = 2*z2
    u, v, w = x*x-y*y, 2*x*y, x*x+y*y
    require(u**2 + v**2 == w**2, "cone equation")
    require(z1*u+z2*v+z3*w == h*((a*x+b*y)**2+(c*x+d*y)**2),
            "quadratic flight time")
    require(z3**2-z1**2-z2**2 == h**2*(a*d-b*c)**2, "metric determinant")
    # d/dtheta acts by -y*d/dx + x*d/dy on the unit circle.
    def rot(p):
        return -y*p.derivative("x") + x*p.derivative("y")
    X, Y = a*x+b*y, c*x+d*y
    require(X*rot(Y)-Y*rot(X) == (a*d-b*c)*w, "angular density")
    jac = u*rot(xi*v) - v*rot(xi*u)
    require(jac == (1 if mut == "jac" else 2)*xi*w**2, "frequency Jacobian")
    # Inverse squared time derivative by implicit differentiation.
    s, T = variables("s T")
    require((s**2).derivative("s")*T**2*s == 2*T**2*s**2,
            "change of time weight")
    return "6 formal identities over Q"


def exponents(mut=""):
    half = Q(1, 2)
    p = 6
    # All powers below are powers of N, ignoring arbitrary epsilon loss.
    cap_count = half
    cap_l2_squared = -1 - half
    boundary_width = -half if mut == "strip" else -1
    cap_sup = max(-half, boundary_width+half)
    cap_pth = cap_l2_squared + (p-2)*cap_sup
    bd = Q(3-2, 4)-Q(3, 2*p)
    total = p*bd + Q(p, 2)*cap_count + cap_pth
    require((cap_sup, cap_pth, bd, total) == (-half, -Q(7, 2), 0, -2),
            "sector sixth moment")
    dimension = 4 if mut == "volume" else 3
    balls = total + dimension
    require((balls, balls-2, p+dimension) == (1, -1, 9), "projected covering")
    a = Q(7, 8)
    length = (1-a)/2
    require(length > 0 and length+a-1 < 0, "long segment averaging")
    # Prove both strict summability choices as polynomial identities.
    gap, d = variables("gap d")
    a = 1-gap*Q(1, 4)
    eps = gap*(1 if mut == "loss" else Q(1, 4))
    source = 2 - (1+gap) - a*(1-eps)
    require(source == -gap*Q(1, 2)-gap**2*Q(1, 16), "source summability")
    union = d+gap*Q(1, 4)+a*(1+eps-(1+d+gap))
    # For d<=1 and 0<gap<=1 all terms here are nonpositive.
    require(union == -gap*Q(1, 16)-gap*(1-d)*Q(1, 4)
            -3*gap*(1-gap)*Q(1, 16), "source-set summability")
    return "cap L6^6=N^(-7/2), total=N^(-2), balls=N^1, area=N^(-1) up to losses"


def radial(mut=""):
    # Expand (1+Tr)(1+Hr)r/H. Use H=T^b and r=c*T^(-q).
    q = Q(1, 4) if mut == "rate" else Q(1, 3)
    M = Q(3, 4) if mut == "cutoff" else Q(1, 2)

    def terms(b):
        return tuple((i+j*b-b-(1+i+j)*q, 1+i+j)
                     for i, j in product(range(2), repeat=2))

    low = terms(1-M)
    block = terms(Q(1, 3))
    require(low[-1] == (0, 3), "critical cubic term")
    require(all(e < 0 for e, _ in low[:-1]), "low frequency remainder")
    require(tuple(power for e, power in block if e == 0) == (2, 3)
            and max(e for e, _ in block) == 0, "window limit")
    r, s, x, y, T, H = variables("r s x y T H")
    require((1+T*r)*(1+H*r)*r == r+H*r**2+T*r**2+T*H*r**3, "radial expansion")
    # Apply diag(1/r,r) to a closing vector (r*x,r*y).
    # The loss in squared norm relative to the normalized input (x,y)
    # is (1-r^2)(1+r^2)y^2, nonnegative for 0<r<=1.
    yprime = r*y if mut == "vertical" else r*r*y
    require((x**2+y**2)-(x**2+yprime**2) == (1-r**2)*(1+r**2)*y**2,
            "closing scale")
    require((s+2*r)*r-(s-2*r)*r == 4*r*r, "old time interval width")
    # Summing inverse lengths with a quadratic bound over dyadic shells.
    for j in range(16):
        top = 2**j
        bound = sum(Q(2**(2*k)*2, 2**k) for k in range(j+1))
        require(bound < 4*top, "inverse length sum")
    return "T powers in (16) = " + ", ".join(str(e) for e, _ in low)


# A genus-two origami. Crossing right interchanges 0 and 1, crossing up
# interchanges 0 and 2. The vertex commutator has a single three-cycle.
RIGHT = (1, 0, 2)
UP = (2, 1, 0)


def follow_by_development(x, sheet, a, b, n):
    """From (x,0), flow with velocity (a/b,1) for n vertical units."""
    events = [(Q(k), 1) for k in range(1, n+1)]
    for j in range(1, int(x+Q(a*n, b))+1):
        events.append(((j-x)*b/a, 0))
    events.sort()
    if any(t1 == t2 for (t1, _), (t2, _) in zip(events, events[1:])):
        return None  # vertex
    for _, typ in events:
        sheet = (RIGHT, UP)[typ][sheet]
    return sheet, x+Q(a*n, b) - int(x+Q(a*n, b))


def follow_by_rows(x, sheet, a, b, n, mut):
    slope = Q(a, b)
    for _ in range(n):
        x += slope
        if x == 1:
            return None
        if x > 1:
            x -= 1
            sheet = RIGHT[UP[sheet]] if mut == "gluing" else UP[RIGHT[sheet]]
        else:
            sheet = UP[sheet]
    return sheet, x


def strips(mut=""):
    cycle = tuple(RIGHT[UP[RIGHT[UP[i]]]] for i in range(3))
    require(len({0, cycle[0], cycle[cycle[0]]}) == 3, "one vertex")
    require(1-6+3 == 2-2*2, "Euler characteristic")
    tests = crossings = intervals = 0
    for a, b in ((2, 5), (5, 13), (17, 19), (31, 47)):
        for n in (1, 2, 5, 9, 14, 23, 50):
            end = n if mut == "last" else n+1
            cuts = sorted({Q(0), Q(1)} | {Q(-k*a, b) % 1 for k in range(1, end)})
            require(len(cuts)-1 <= n+1, "linear strip bound")
            for x in cuts[1:-1]:
                require(follow_by_development(x, 0, a, b, n) is None, "cut is singular")
                crossings += 1
            for lo, hi in zip(cuts, cuts[1:]):
                # Exhaust all potential row collisions in this open interval.
                require(all(not (lo < Q(-k*a, b) % 1 < hi) for k in range(1, n+1)),
                        "missing vertex cut")
                intervals += 1
                for sheet in range(3):
                    displacements = set()
                    for frac in (Q(1, 7), Q(1, 2), Q(6, 7)):
                        x = lo + frac*(hi-lo)
                        exact = follow_by_development(x, sheet, a, b, n)
                        require(exact is not None, "regular interior")
                        require(exact == follow_by_rows(x, sheet, a, b, n, mut),
                                "edge permutation order")
                        displacements.add((exact[0], exact[1]-x))
                        tests += 1
                    require(len(displacements) == 1, "strip translation")
    return f"{intervals} open strips, {crossings} singular cuts, {tests} ray comparisons"


def time_windows(mut=""):
    # Exact vertical rays on the auxiliary square torus. The preimage of
    # |s*r - m| <= 2*r^2 for integral m is a closed interval. Clip all
    # nonempty intervals against the time window, checking their endpoints.
    count = 0
    for den in (3, 5, 8, 13):
        r = Q(1, den)
        for T in (den, den**2, den**3):
            for H in (Q(1, 2), Q(den), Q(T)):
                lo, hi = Q(T), T+H
                total = Q(0)
                for m in range(int(lo*r)-1, int(hi*r)+3):
                    left = max(lo, (m-2*r*r)/r)
                    right = min(hi, (m+2*r*r)/r)
                    if left > right:
                        continue
                    width = right-left
                    require(width <= (2 if mut == "width" else 4)*r, "time width")
                    require(all(abs(s*r-m) <= 2*r*r for s in (left, right)),
                            "vertical period condition")
                    total += width
                    count += 1
                require(total <= 4*r*(2+H*r), "torus union bound")
    return f"{count} clipped intervals on 36 exact torus windows"


def l_surface(mut=""):
    # In the basis (1, sqrt(2)), coordinates add and subtract componentwise.
    # The second coordinate is independent over Q by irrationality of sqrt(2).
    zero, one, root, w = (0, 0), (1, 0), (0, 1), (1, 1)
    coords = ((zero, zero), (one, zero), (w, zero), (w, one),
              (one, one), (one, w), (zero, w), (zero, one))
    if mut == "edge":
        coords = coords[:-1] + ((zero, root),)
    pairs = ((0, 1, 6, 5), (1, 2, 4, 3), (2, 3, 0, 7), (4, 5, 7, 6))

    def displacement(i, j):
        return tuple(tuple(v-u for u, v in zip(a, b))
                     for a, b in zip(coords[i], coords[j]))

    edges, periods = set(), set()
    labels = list(range(8))
    for i, j, k, l in pairs:
        edges.update(((i, j), (l, k)))
        vec = displacement(i, j)
        require(vec == displacement(k, l), "edge translation")
        periods.add(vec)
        for a, b in ((i, k), (j, l)):
            labels = [labels[a] if t == labels[b] else t for t in labels]
    require(edges == {(i, (i+1) % 8) for i in range(8)}, "boundary pairs")
    vertices = len(set(labels))
    require(vertices == 1 and vertices-len(pairs)+1 == -2, "surface genus")
    require(periods == {(one, zero), (root, zero), (zero, one), (zero, root)},
            "four periods")
    return "1 vertex, genus 2, periods 1 and sqrt(2) on each axis"


def main():
    print("PC-008861 | Partial Result | deterministic rational verification")
    checks = (cone, exponents, radial, strips, time_windows, l_surface)
    for check in checks:
        print(f"PASS {check.__name__} | {check()}")
    faults = (
        (cone, "cross", "quadratic flight time"),
        (cone, "jac", "frequency Jacobian"),
        (exponents, "strip", "sector sixth moment"),
        (exponents, "volume", "projected covering"),
        (exponents, "loss", "source summability"),
        (radial, "rate", "critical cubic term"),
        (radial, "cutoff", "low frequency remainder"),
        (radial, "vertical", "closing scale"),
        (strips, "last", "missing vertex cut"),
        (strips, "gluing", "edge permutation order"),
        (time_windows, "width", "time width"),
        (l_surface, "edge", "edge translation"),
    )
    for check, mutation, expected in faults:
        try:
            check(mutation)
        except AssertionError as exc:
            require(str(exc) == expected, f"unexpected rejection for {mutation}")
            print(f"REJECT {mutation} | {expected}")
        else:
            raise AssertionError(f"mutation survived: {mutation}")
    print(f"PASS {len(checks)} groups and {len(faults)} expected rejections")
    print("Checked finite identities and examples. Analytic theorems require proof review.")


if __name__ == "__main__":
    main()
