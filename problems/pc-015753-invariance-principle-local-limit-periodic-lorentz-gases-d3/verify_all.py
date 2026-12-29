"""Exact finite audits for proof.md. Does not verify the analytic theorems."""
from fractions import Fraction as F
from itertools import product


class Failure(Exception):
    pass


def require(ok, key):
    if not ok:
        raise Failure(key)


class Poly:
    """Sparse commutative polynomials over Q. A monomial is a tuple of names."""

    def __init__(self, terms):
        self.terms = {m: F(v) for m, v in terms.items() if v}

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Poly) else Poly({(): F(x)})

    def __add__(self, other):
        terms = self.terms.copy()
        for m, v in self.coerce(other).terms.items():
            terms[m] = terms.get(m, 0) + v
        return Poly(terms)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = {}
        for m, v in self.terms.items():
            for n, w in self.coerce(other).terms.items():
                mn = tuple(sorted(m + n))
                result[mn] = result.get(mn, 0) + v * w
        return Poly(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("power")
        x = self.coerce(1)
        for _ in range(n):
            x = x * self
        return x

    def __eq__(self, other):
        return self.terms == self.coerce(other).terms


def variables(names):
    return tuple(Poly({(name,): 1}) for name in names.split())


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(a, x):
    return tuple(a * b for b in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def walk(mut):
    # The exterior gaps with max m form the boundary of a square.
    m, r, n, s, q, q1, q2, k, l = variables("m r n s q q1 q2 k l")
    count = 2 * m + (0 if mut == "omit corner" else 1)
    require((m + 1)**2 - m**2 == count, "gap count")
    # Multiply the series sum (2m+1)r^m by (1-r)^2 coefficientwise.
    require(3 - 2 == 1 and
            count - 2*(2*(m-1)+1) + (2*(m-2)+1) == 0, "gap series")
    # Bounded linear interpolation on a submesh increment, n*s <= 1.
    require(s**2 - n**2*s**4 == s**2*(1-n*s)*(1+n*s), "mesh")
    require(k + q1 - q + l + q2 - q1 == k+l+q2-q, "lift")
    require(-(k+q1-q) == -k+q-q1, "reversal")


def rectangle(mut):
    # On the two graph tangent planes write A = L^t L + h I,
    # B = -(M^t M + g I), with h,g > 0. The two matrices are independent.
    x, y, h, g, a, b, c, d, e, f, i, j = variables("x y h g a b c d e f i j")
    v = (x, y)

    def plane(l1, l2, margin):
        return add(add(scale(dot(l1, v), l1), scale(dot(l2, v), l2)),
                   scale(margin, v))

    av = plane((a,b), (c,d), h)
    bv = scale(1 if mut == "wrong reflection" else -1,
               plane((e,f), (i,j), g))
    zero = (0, 0)
    # The base polygon is collinear, the full (y,z) polygon is not.
    points = [(zero,zero), (v,av), (scale(2,v),add(av,bv)), (v,bv), (zero,zero)]
    area = 0
    for (p,z), (p1,z1) in zip(points, points[1:]):
        area += F(1,2) * dot(add(z,z1), add(p1,scale(-1,p)))
    expected = ((a*x+b*y)**2+(c*x+d*y)**2+(e*x+f*y)**2+
                (i*x+j*y)**2+(h+g)*(x**2+y**2))
    require(area == expected, "circulation")
    # Canonical form on the impact section, including the base Hessian.
    kappa, cosine, norm2, incoming = variables("kappa cos norm2 incoming")
    kick = 2*kappa*cosine*norm2
    require(incoming + kick - kappa*cosine*norm2 ==
            incoming + kappa*cosine*norm2, "curvature sign")


def selection(mut):
    union, bad, err = F(7,16), F(1,128), F(1,128)
    available = union - bad - 4*(err+bad)
    require(available >= F(1,4), "regular mass")
    chord = F(5,4)
    sq = 2*(1-F(1,4)**2)
    pmin = (sq-chord**2)/(4-chord**2)
    require(sq == F(15,8) and pmin == F(5,39), "phase spread")
    width = F(1,4) if mut == "wide arcs" else F(1,16)
    require(chord - 2*width > 1, "arc separation")
    require(4-1 < F(7,4)**2, "chord contraction")
    # Eq. (12), source/target normalizations and cancellation of p_j.
    pi, pj, tent, ratio = variables("pi pj tent ratio")
    require(pi*(pj*tent)*ratio == pj*(pi*tent*ratio), "target density")


def transport(mut):
    # The symbols denote independent complex coefficients. The polynomial
    # identities also hold when source and target measures are disjoint.
    c, a, b, y, q, p, u, v = variables("c a b y q p u v")
    source, copy, target = a*q*u, y*p*v, b*p*v
    diff = source-copy
    out = (1+c)*source + (c if mut == "wrong pair sign" else -c)*diff
    out += (b-c*y)*p*v
    require(out == source+target, "paired expansion")
    # One-step residual. D_old weighted by its flight minus D_new.
    x, x1, z, z1, alpha, beta, eta = variables("x x1 z z1 alpha beta eta")
    residual = (x*alpha - z*beta) - (x1*alpha - z1*eta)
    by_loss = (x-x1)*alpha - (z-z1)*beta
    by_loss += z1*(eta-beta) if mut != "omit phase correction" else 0
    require(residual == by_loss, "moving partner")
    # Formal transport T is a nonnegative power of t applied to a label D_j.
    # This implements the free module on those labels, with no relations.
    t, = variables("t")
    ds = variables(" ".join("D%d" % k for k in range(25)))
    rhs = ds[0]
    for k in range(24):
        ek = t*ds[k] - ds[k+1]
        rhs = ds[k+1] + t*(rhs-ds[k]) + ek
        require(rhs == t**(k+1)*ds[0], "transport telescope")
    # Same step with arbitrary previous history.
    d, d1, past = variables("d d1 past")
    require(d1 + t*past + (t*d-d1) == t*(d+past), "transport induction")


def accounting(mut):
    # Four offsets for the positive/negative real/imaginary parts.
    x, y, l, r, d, m, w = variables("x y l r d m w")
    require(2*(x**2+y**2)-(x+y)**2 == (x-y)**2, "split norm")
    require((x+d)-(l+d) == x-l and (y+d)-(r+d) == y-r, "offsets")
    require(2 < (3-1)**2, "split cost")
    # d1=(1-r)/192 implies sum 3*d1*r^k = 1/64, for 0<r<1.
    require(3*F(1,192)*(1-r) == F(1,64)*(1-r), "tail budget")
    eps = F(1,256)
    phase = F(2) if mut == "lose chord saving" else F(7,4)
    pair = phase*(1+2*eps) + 3*eps + F(1,64)
    require(pair < F(15,8), "return budget")
    require(1-2*m + F(15,8)*m == 1-m*F(1,8), "unpaired cost")
    # With m replaced by the uniform lower bound, the inflation allowed
    # by convexity of the exponential leaves the displayed slack in 6.4.
    require(1-m*F(1,8)+m*F(1,16) == 1-m*F(1,16), "exponential slack")
    require((1-m*F(1,16))*w + m*w*F(1,16) == w, "induction")
    return pair


def clock(mut):
    # Absolute-value threshold behind (25) and the floor under the weight.
    require(2*F(1,4)+F(1,4) < 1, "half event")
    # t = na + O(sqrt(t)), a = z^2. Encode powers of z explicitly.
    # n^{-2} contributes z^4, age integration contributes z^2,
    # and dw after scaling the time coordinate contributes z^{-3}.
    d = 3
    dim = d if mut == "omit real Fourier coordinate" else d+1
    require(F(dim,2) == 2, "joint Fourier scale")
    require(F(dim,2)-F(1,2) == F(d,2), "count mesh")
    jac = -3 if mut != "wrong clock Jacobian" else -1
    require(dim + 2 + jac == d, "clock scaling")
    # In each example, different initial and final flights cut the cube.
    # Verify the partition and normalization from rational interval lengths.
    flights = [
        (F(1,6), (F(-1,3),F(2,7),F(0)), (F(1),F(0),F(0)), F(8,3)),
        (F(1,3), (F(1,6),F(1,3),F(1,2)), (F(0),F(-1),F(0)), F(5,2)),
        (F(1,2), (F(3,2),F(-4,5),F(1,7)), (F(3,5),F(0),F(4,5)), F(7,4)),
    ]
    mean = sum(p*t for p,q,v,t in flights)
    require(sum(p for p,q,v,t in flights) == 1 and mean != 1, "flight law")

    def floor(x):
        return x.numerator // x.denominator

    def label(q,v,u):
        return tuple(floor(a+b*u) for a,b in zip(q,v))

    def split(flight):
        p, q, v, t = flight
        require(dot(v,v) == 1, "unit speed")
        cuts = {F(0), t}
        for a,b in zip(q,v):
            if b:
                lo, hi = sorted((a,a+b*t))
                for j in range(floor(lo),floor(hi)+2):
                    time = (j-a)/b
                    if 0 < time < t:
                        cuts.add(time)
        cuts = sorted(cuts)
        pieces = []
        for l,r in zip(cuts,cuts[1:]):
            u = (l+r)/2
            pieces.append((label(q,v,u),u,r-l))
        require(sum(u[2] for u in pieces) == t and len(pieces)>1, "face cuts")
        return pieces

    cases = [split(flight) for flight in flights]
    total, count = F(0), 0
    delta = (3,-2,7)
    for i,j in product(range(len(flights)),repeat=2):
        pi, qi, vi, ti = flights[i]
        pj, qj, vj, tj = flights[j]
        for (left, u, du), (right, v, dv) in product(cases[i],cases[j]):
            r = u-v
            require(0 <= u-r < tj and label(qj,vj,u-r)==right, "end age")
            k = add(add(delta,left),scale(-1,right))
            sign = 1 if mut == "wrong initial cell" else -1
            actual = add(add(k,right),scale(sign,left))
            require(actual == delta, "cell lift sign")
            total += pi*pj*du*dv
            count += 1
    divisor = 1 if mut == "skip Liouville factor" else mean
    require(total/divisor == mean, "age normalization")
    return count, mean


def audit(mut=None):
    walk(mut)
    rectangle(mut)
    selection(mut)
    transport(mut)
    pair = accounting(mut)
    cells, mean = clock(mut)
    return pair, cells, mean


def main():
    pair, cells, mean = audit()
    print("PC-015753 | Partial Result | exact finite audits")
    print("PASS walk, reversal, gap-count and interpolation identities")
    print("PASS transverse graph circulation and curvature signs")
    print("PASS regular mass and phase separation (pair fraction >= 5/39)")
    print("PASS paired expansion, moving phase and transport induction")
    print("PASS return cost per paired unit = %s < 15/8" % pair)
    print("PASS joint Fourier exponent and clock scaling")
    print("PASS %d age rectangles, normalized mass = %s" % (cells, mean))
    mutations = [
        ("omit corner", "gap count"),
        ("wrong reflection", "circulation"),
        ("wide arcs", "arc separation"),
        ("wrong pair sign", "paired expansion"),
        ("omit phase correction", "moving partner"),
        ("lose chord saving", "return budget"),
        ("omit real Fourier coordinate", "joint Fourier scale"),
        ("wrong clock Jacobian", "clock scaling"),
        ("wrong initial cell", "cell lift sign"),
        ("skip Liouville factor", "age normalization"),
    ]
    for name, expected in mutations:
        try:
            audit(name)
        except Failure as failure:
            if str(failure) != expected:
                raise
            print("REJECT %s [%s]" % (name, failure))
        else:
            raise RuntimeError("undetected negative control " + name)
    print("PASS all %d negative controls rejected at intended checks" % len(mutations))
    print("Scope: finite algebra only. Analytic arguments and inputs require review.")


if __name__ == "__main__":
    main()

