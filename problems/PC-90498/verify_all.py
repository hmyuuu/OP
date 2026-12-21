#!/usr/bin/env python3
"""Certificate checks for the spherical triangle enclosure bounds. Python 3 stdlib."""
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


class Rejected(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Rejected(message)


def rational(x):
    return F(str(x))


def cos_bounds(x):
    # Maclaurin polynomial through degree 41, then the Lagrange remainder.
    x = rational(x)
    require(0 <= x <= 4, "cos input")
    term = total = F(1)
    for k in range(1, 21):
        term *= -x*x / ((2*k-1)*(2*k))
        total += term
    err = x**42 / factorial(42)
    return total-err, total+err


def cos_lo(x):
    return cos_bounds(x)[0]


def cos_hi(x):
    return cos_bounds(x)[1]


class I:
    """Closed interval with rational endpoints."""
    def __init__(self, lo, hi=None):
        self.lo = rational(lo)
        self.hi = self.lo if hi is None else rational(hi)
        require(self.lo <= self.hi, "interval order")

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        o = box(other)
        return I(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        o = box(other)
        v = [x*y for x in (self.lo, self.hi) for y in (o.lo, o.hi)]
        return I(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = box(other)
        require(o.lo > 0, "positive denominator")
        return self * I(1/o.hi, 1/o.lo)

    def __lt__(self, other):
        return self.hi < box(other).lo

    def __gt__(self, other):
        return self.lo > box(other).hi


def box(x):
    return x if isinstance(x, I) else I(x)


# 3 < pi < 4 locates the first cosine zero in (1.5, 2).
PI = I("3.141592653589", "3.141592653590")
require(cos_lo(PI.lo/2) > 0 > cos_hi(PI.hi/2), "pi bracket")


def cos_i(x):
    x = box(x)
    require(0 <= x.lo and x < PI, "cos monotonic range")
    return I(cos_lo(x.hi), cos_hi(x.lo))


def angle(lo, cosine):
    a = I(lo, rational(lo)+F(1, 10**10))
    require(0 < a < PI and cos_lo(a.lo) > cosine > cos_hi(a.hi),
            "acos bracket " + str(lo))
    return a


def check_price(q, L, x, lower):
    """Prove g(x)>lower by checking c(x+lower)<L+x."""
    y = x + lower
    require(0 < y < L/2 and 0 < x, "price domain")
    cos_c = ((1+q)*cos_i(L+y) + (1-q)*cos_i(L-y))/2
    require(cos_c > cos_i(L+x), "inverse chord price")


def check_distance(q, upper, degrees):
    t_max = F(upper)
    require(0 < t_max < 1 and t_max**2 > 4*(1-q)/(1+2*q),
            "tangent ratio upper bound")
    eta2_low = F(2, 3)*(1-t_max)**2/(8+t_max**2)
    require(eta2_low > (PI.hi*F(degrees)/180)**2, "vertex outside tile")
    print("Forced vertex distance exceeds", degrees, "degrees.")


def check_threshold(q_text, a_text, s_text, price, comp=None):
    q, B = F(q_text), F(price)
    a = angle(a_text, q/(1+q))
    L = PI-a
    side = angle(s_text, q)
    deg = 180*side/PI
    A, h = 3*a-PI, 2*PI-5*a
    G21, G22 = 4*PI-21*A, 4*PI-22*A
    require(A > 0 and h > 0 and L > PI/2, "base angles")
    # cos(w)^2 = 2q^2/(1+q) and pi/4 < w < pi/3.
    require(F(1, 4) < 2*q*q/(1+q) < F(1, 2), "diameter bounds")
    check_price(q, L, a-PI/3, B)
    require(6*B > G22, "22 tile cost")
    if comp:
        x, b = map(F, comp)
        require(6*B > G21, "21 tile cost")
        require(3*B+A-4*h > 14*x, "endpoint transfer")
        check_price(q, L, I(x), b)
        require(3*B+14*b > G21, "single T junction")
    if q == F(1, 2):
        require(4*PI < 23*A and G22 > 0, "ordinary area bound")
        require(3*B > G22, "22 excludes a flat plus three")
        require(6*B-G21 > F("0.498"), "six fan overlap")
        require(3*B-G22 > F("0.305"), "half fan overlap")
        check_exception_bounds(a, A, h, G21, G22)
    if q == F("0.5102"):
        require(F("59.3228") < deg < F("59.3229"), "21 side")
        check_distance(q, "0.984739", "0.238")
    if q == F("0.5249"):
        require(F("58.3384") < deg < F("58.3385"), "22 side")
        check_distance(q, "0.962869", "0.581")
    print("q =", q_text, "  g(alpha - pi/3) >", price,
          "  triangular tiling upper bound", 20 if comp else 21)


def check_exception_bounds(a, A, h, G21, G22):
    w = (PI-a)/2
    R = PI/2-a
    require(F(".955") < w < F(".956") and R > F(".339"), "w and r")
    require(2*G21 < F("1.98") and 2*G22 < F(".877"), "angular budgets")
    require(10*w-2*G21 > 2*PI, "one exceptional tile has <10 sides")
    require(2*PI-4*a+6*h > 2*G21, "interior vertices have degree five")
    require(7*h > 2*G22 and 3*R > 2*G22, "pure vertices and obtuse corners")
    require(2*G22-R < F(".54") and 2*G22-2*R < F(".20"), "obtuse excess")
    require(cos_i(w-F(".20"))*cos_i(".54") > cos_i(w),
            "one obtuse corner length estimate")
    tau = F(".17157")
    require((3-tau)**2 > 8, "tau < 3 - 2 sqrt(2)")
    for v in range(7):
        low = (20-2*v)*w-F(".40")
        high = (2*A+G22-v*h/2)/tau
        require(low > high + F(".48"), "interface perimeter v=" + str(v))
    print("Perimeter contradictions checked for all 7 pure vertex counts.")


def ico():
    # Cyclic lists, with the opposite order on the two ends of every edge.
    adj = {10: list(range(5)), 11: list(range(9, 4, -1))}
    for i in range(5):
        j, k = (i+1) % 5, (i-1) % 5
        adj[i] = [10, k, k+5, i+5, j]
        adj[i+5] = [i, k+5, 11, j+5, j]
    return adj


def check_ico(adj):
    require(set(adj) == set(range(12)), "vertex list")
    for u, row in adj.items():
        require(len(row) == len(set(row)) == 5 and u not in row, "link")
        for i, v in enumerate(row):
            require(u in adj[v], "adjacency")
            require(adj[v][adj[v].index(u)-1] == row[(i+1) % 5],
                    "oriented link")
    faces = [t for t in combinations(adj, 3)
             if all(y in adj[x] for x, y in combinations(t, 2))]
    require(len(faces) == 20, "icosahedral face count")
    # Gram matrix of the two rings from the proof. Entries a+b/sqrt(5).
    def gram(i, j):
        if i == j:
            return (1, 0)
        if i >= 10 or j >= 10:
            if i >= 10 and j >= 10:
                return (-1, 0)
            return (0, 1 if (max(i, j) == 10) == (min(i, j) < 5) else -1)
        if (i < 5) == (j < 5):
            return (0, 1 if (i-j) % 5 in (1, 4) else -1)
        d = (min(i, j) - max(i, j)) % 5
        return (-1, 0) if d == 3 else (0, 1 if d in (0, 1) else -1)

    for i, j in combinations(adj, 2):
        require((gram(i, j) == (0, 1)) == (j in adj[i]), "Gram adjacency")
    for t in faces:
        for j in adj:
            z = [gram(i, j) for i in t]
            a, b = sum(x for x, _ in z), sum(y for _, y in z)
            if j in t:
                require((a, b) == (1, 2), "face plane")
            else:
                require(a <= 0 and b <= 3, "strict support")
    print("Icosahedron verified, 20 supporting faces and 60 oriented edges.")


def closes(adj, start, word):
    a, b = start
    for j in word:
        a, b = b, adj[b][(adj[b].index(a)+j) % 5]
    return (a, b) == start


def check_disk(adj):
    for e in (4, 6, 8):
        candidates = 0
        for word in product((2, 3, 4), repeat=e):
            if 2*sum(word) != 10+5*e:
                continue
            candidates += 1
            for a, row in adj.items():
                for b in row:
                    require(not closes(adj, (a, b), word), "closed boundary")
        require(candidates > 0, "nonempty case list")
        print("Disk perimeter", e, ":", candidates, "words x 60 starts, 0 closures.")
    require(closes(adj, (10, 0), (4, 4, 4)), "positive walk control")


def negative(label, func):
    try:
        func()
    except Rejected as exc:
        print("Negative control rejected (" + label + "):", exc)
        return
    raise Rejected("negative control accepted: " + label)


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    adj = ico()
    check_ico(adj)
    check_disk(adj)
    params = [
        ("0.5", "1.2309594173", "1.0471975511", "0.24795", ("0.05582", "0.05961")),
        ("0.5102", "1.2261795099", "1.0353790095", "0.22694", ("0.04346", "0.04381")),
        ("0.5249", "1.2193891904", "1.0181987041", "0.20038", None),
    ]
    for p in params:
        check_threshold(*p)
    broken = ico()
    broken[0].reverse()
    negative("reversed link", lambda: check_ico(broken))
    negative("overstated price", lambda: check_threshold(*params[0][:3], "0.248"))
    print("PASS. The bounds apply under the geometric hypotheses in proof.md.")


if __name__ == "__main__":
    main()
