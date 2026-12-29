"""Exact finite checks for PC-013960. No files, network, or numerical packages."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial


class Mismatch(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Mismatch(label)


# Small sparse polynomials. A monomial is a sorted tuple of variable names.
class Poly:
    def __init__(self, data):
        self.d = {key: v for key, v in data.items() if v}

    @staticmethod
    def cast(x):
        return x if isinstance(x, Poly) else Poly({(): F(x)})

    def __add__(self, other):
        z = self.d.copy()
        for k, v in Poly.cast(other).d.items():
            z[k] = z.get(k, 0) + v
        return Poly(z)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        z = {}
        other = Poly.cast(other)
        for k, v in self.d.items():
            for l, w in other.d.items():
                m = tuple(sorted(k + l))
                z[m] = z.get(m, 0) + v*w
        return Poly(z)

    __rmul__ = __mul__

    def __pow__(self, n):
        z = Poly.cast(1)
        for _ in range(n):
            z = z*self
        return z

    def __eq__(self, other):
        return self.d == Poly.cast(other).d

    def on_circle(self):
        # Divide by Y^2 + X^2 - 1, retaining a remainder linear in Y.
        z = {}
        for k, v in self.d.items():
            n, b = divmod(k.count("Y"), 2)
            base = tuple(t for t in k if t != "Y") + ("Y",)*b
            for i in range(n+1):
                key = tuple(sorted(base + ("X",)*(2*i)))
                z[key] = z.get(key, 0) + v*comb(n, i)*(-1)**i
        return Poly(z)


def variables(s):
    return tuple(Poly({(letter,): F(1)}) for letter in s)


H = F(1, 2)
I = range(2)
PAIRS = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def wedge(x, y):
    return x[0]*y[1]-x[1]*y[0]


def neg(x):
    return (-x[0], -x[1])


def mat(a, b, c):
    return ((a, b), (b, c))


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def tr(A):
    return A[0][0]+A[1][1]


def polar(A, B):
    return tr(A)*tr(B)-sum(dot(x, y) for x, y in zip(A, B))


def stress(v, w, flip=False):
    s = 1 + dot(v, w)*(-1 if flip else 1)
    return tuple(tuple(H*(int(i == j)*s-v[i]*w[j]-v[j]*w[i])
                       for j in I) for i in I)


def differential(m=""):
    a, b, c, d, e, f, x, y = variables("abcdefxy")
    k = (x, y)
    A, B = mat(a, b, c), mat(d, e, f)
    Ak, Bk = mv(A, k), mv(B, k)
    rhs = tr(A)*dot(k, Bk)+tr(B)*dot(k, Ak)
    rhs += (2 if m == "green-sign" else -2)*dot(Ak, Bk)
    check(dot(k, k)*polar(A, B) == rhs, "Fourier determinant")

    # Christoffel symbols for conformal factor exp(2 omega), k = d omega.
    def christ(i, j, l):
        return int(l == i)*k[j]+int(l == j)*k[i]-int(i == j)*k[l]

    for j in I:
        extra = sum(christ(i, l, i)*A[l][j]+christ(i, l, j)*A[i][l]
                    for i, l in product(I, repeat=2))
        check(extra == (3 if m == "metric" else 4)*Ak[j]-k[j]*tr(A),
              "conformal divergence")

    T = mat((a*a+x*x-y*y)*H, x*y, (a*a+y*y-x*x)*H)
    check(tr(T) == a*a and 2*polar(T, T) == a**4-dot(k, k)**2,
          "scalar stress determinant")

    # At a normal-coordinate point in a line gauge with vanishing connection.
    # Rows of K are D_i D_j U, not assumed symmetric. At h=1 in scaled units.
    u, U, r, s, t, w, g, l, o, p, q, z, h = variables("uUrstwglopqzh")
    du, DU = (r, s), (t, w)
    K, L = ((p, q), (z, h)), mat(g, l, o)
    for j in I:
        deriv = DU[j]*u+U*du[j]
        deriv += sum(K[i][i]*du[j]+DU[i]*L[i][j]+K[i][j]*du[i]
                     +DU[j]*L[i][i]-K[j][i]*du[i]-DU[i]*L[j][i] for i in I)
        curl = sum((K[i][j]-K[j][i])*du[i] for i in I)
        expected = (tr(K)+U)*du[j]+DU[j]*(tr(L)+u)
        check(deriv == expected+(0 if m == "curl" else 1)*curl,
              "line connection curvature")
    # At omega=0 in conformal coordinates, covector xi evolves by
    # xi' = 2 |xi|^2 grad(omega). Get the frame connection independently
    # from the second component of nabla_i (exp(-omega) partial_1).
    xi = du
    gamma = tuple(christ(i, 0, 1) for i in I)
    xidot = tuple(2*dot(xi, xi)*v for v in k)
    spin = (-2 if m == "spin" else 2)*dot(gamma, xi)
    check(wedge(xi, xidot)+dot(xi, xi)*spin == 0, "angular transport")
    # Coordinate scaling in the crossing integral, lambda times an area.
    for lam, V, r0 in product((F(7, 4), F(3, 2)), (F(1), F(5)), (F(2, 3), F(3, 5))):
        chart_det = r0/lam
        flat = (V*lam)**2*chart_det**2/(V*lam*chart_det)
        check(flat == V*r0**(2 if m == "jacobian" else 1), "crossing Jacobian")


def resonance(m=""):
    X, Y = variables("XY")
    v, w = (1, 0), (X, Y)
    vec = (v, neg(v), w, neg(w))
    S = stress(v, w)
    check(all(Poly.cast(t).on_circle() == 0 for t in mv(S, (1+X, Y))),
          "common kernel")
    total = 0
    for i, j, k, l in PAIRS:
        D = polar(stress(vec[i], vec[j], m == "stress"),
                  stress(vec[k], vec[l], m == "stress"))
        total += D
        check(Poly.cast(D-(Y*Y if i == 0 and j == 1 else 0)).on_circle() == 0,
              "pair selection")
    check((total-Y*Y).on_circle() == 0, "pair sum")
    # Sum over all four-slot assignments of the actual jet symbols.
    # A gradient contributes i v and Hessian -v v^t, hence the minus in q.
    q = grad = det2 = 0
    for a, b, c, d in permutations(vec):
        q -= (1 if m == "Q-factor" else 2)*wedge(a, b)*wedge(c, d)*dot(b, d)
        grad += dot(a, b)*dot(c, d)
        det2 += H*H*wedge(a, b)**2*wedge(c, d)**2
    check((q+grad-24).on_circle() == 0, "positive jet versus signed difference")
    check((q-16*Y*Y).on_circle() == 0, "positive jet coefficient")
    check((det2-4*Y**4).on_circle() == 0, "Hessian slot determinant")
    # Formal (cos s - cos t) / (s^2 - t^2) to order 18.
    s, t = variables("st")
    left = right = 0
    for j in range(1, 10):
        c = F((-1)**j, factorial(2*j))
        left += c*(s**(2*j)-t**(2*j))
        right += c*sum(s**(2*i)*t**(2*(j-1-i)) for i in range(j))
    check(left == (s-t)*(s+t)*right and right.d[()] == -H, "crossing factor")


def angular(a, b):
    # Integral of cos^a sin^b for circle probability.
    if a % 2 or b % 2:
        return F(0)
    return F(factorial(a)*factorial(b),
             2**(a+b)*factorial(a//2)*factorial(b//2)*factorial((a+b)//2))


def laws(m=""):
    # Wick contractions from the circle covariance in real coordinates.
    def cov(indices):
        return angular(indices.count(0), indices.count(1))

    Q = 2*sum(cov([i, j, i, k])*cov([1-j, 1-k])*(-1)**(j+k)
              for i, j, k in product(I, repeat=3))
    check(Q == 1, "Gaussian Q")
    def fourth(a, b, c, d):
        h = (a, b, c, d)
        return sum(cov(h[i]+h[j])*cov(h[k]+h[l]) for i, j, k, l in PAIRS)
    A, B, C = [0, 0], [0, 1], [1, 1]
    h2 = fourth(A, A, C, C)-2*fourth(A, C, B, B)+fourth(B, B, B, B)
    check(h2 == F(3, 16) == angular(0, 4)*H, "Gaussian Hessian determinant")
    check(angular(8, 0) == F(35, 128) and 3*angular(4, 0)**2 == F(27, 64),
          "fourth moment constants")
    a, b, d, c, r = variables("abdcr")
    check((a+d)**2-4*(a*d-b*b) == (a-d)**2+4*b*b, "density inequality")
    # c is the visible probability and r is twice residual crossing mass.
    mixed = 1 if m == "mixed" else 2
    check(c*c+mixed*c*(1-c)+r-c == c*(1-c)+r, "mixed Liouville mass")
    check(2*angular(0, 2) == 1, "mixed normalization")
    # Irrational angle witness (cos,sin)=(3/5,4/5), checking the first 64 modes.
    z = (1, 0)
    for _ in range(64):
        x, y = z
        z = (3*x-4*y, 4*x+3*y)
        check(z[1] != 0, "two-ray harmonic interpolation")


def sample_weight(m=""):
    # Two recurrence sequences with free adjacent values and cosines.
    a, b, c, d, e, f = variables("abcdef")
    def wave(x, y, r):
        return (2*r*x-y, x, y, 2*r*y-x)
    def residual(z):
        return z[1]*(z[3]+z[1])-z[2]*(z[2]+z[0])
    v, w = wave(a, b, c), wave(e, f, d)
    check(residual(v) == 0, "annihilate one wave")
    check(residual(tuple(i+j for i, j in zip(v, w))) == 2*(d-c)*(a*f-b*e),
          "two-wave recurrence")
    # Gaussian covariance K_l = J_0(l/6). Compare two symbolic computations.
    K = [1, a, b, c]
    terms = [(1, 1, 3), (1, 1, 1), (-1, 2, 2), (-1, 2, 0)]
    wick = 0
    for ((r, i, j), (s, k, l)) in product(terms, repeat=2):
        q = (i, j, k, l)
        wick += r*s*sum(K[abs(q[x]-q[y])]*K[abs(q[z]-q[t])]
                        for x, y, z, t in PAIRS)
    m1, m2, m3 = a, H*(1+b), F(1, 4)*(3*a+c)
    check(wick == (4 if m == "samples" else 8)*(m2-m1*m1-m3*m1+m2*m2),
          "four-sample Gaussian pairing")
    # Alternating terms have ratios <= 9/144. Bound the entire polynomial
    # by monotonicity of each monomial on the positive interval box.
    def enclosure(k):
        terms0 = [F((-k*k)**j, 144**j*factorial(j)**2) for j in range(12)]
        return sum(terms0), sum(terms0[:-1])
    bounds = {key: enclosure(k) for k, key in enumerate("abc", 1)}
    check(all(0 < lo < hi < 1 for lo, hi in bounds.values()), "Bessel boxes")
    lo = hi = F(0)
    for key, factor in wick.d.items():
        left = right = factor
        for name in key:
            small, big = bounds[name]
            left *= small if factor > 0 else big
            right *= big if factor > 0 else small
        lo += left
        hi += right
    n = (lo*10**20)//1
    check(0 < n and hi*10**20 < n+1, "positive sample normalization")
    return n


# Finite torus controls. Scale h=1/R. Coefficients at antipodal frequencies
# are equal integers. Omit the common i on each gradient until taking means.
def conv(u, v):
    out = {}
    for (i, j), a in u.items():
        for (k, l), b in v.items():
            key = i+k, j+l
            out[key] = out.get(key, 0) + a*b
    return out


def pair(u, v):
    return sum(a*v.get(neg(k), 0) for k, a in u.items())


def minus(u, v):
    return {k: u.get(k, 0)-v.get(k, 0) for k in u.keys() | v.keys()}


def finite_waves(R, count=None, m=""):
    half = [(i, j) for i in range(R+1) for j in range(-R, R+1)
            if i*i+j*j == R*R and (i > 0 or j > 0)]
    half = half[:count]
    u = {v: (-1)**n*(1+n % 5) for n, k in enumerate(half) for v in (k, neg(k))}
    norm4 = pair(u, u)**2
    p = [{v: a*v[i] for v, a in u.items()} for i in I]
    Hs = [[{v: -a*v[i]*v[j] for v, a in u.items()} for j in I] for i in I]
    u2 = conv(u, u)
    fourth = pair(u2, u2)
    # Enumerate zero sums via pair multiplicities; check the geometry directly.
    for a, b, c in product(u, repeat=3):
        d = tuple(-a[j]-b[j]-c[j] for j in I)
        if d in u:
            check(neg(a) in (b, c, d), "planar zero sum")
    p2 = [conv(t, t) for t in p]
    grad4 = F(sum(pair(x, y) for x, y in product(p2, repeat=2)), R**4)
    HJp = [minus(conv(row[1], p[0]), conv(row[0], p[1])) for row in Hs]
    Q = F(-2*sum(pair(f, f) for f in HJp), R**6)
    det = minus(conv(Hs[0][0], Hs[1][1]), conv(Hs[0][1], Hs[0][1]))
    det2 = F(pair(det, det), R**8)
    check(Q == fourth-grad4, "wave integration by parts")
    # Independent computation from the atomic direction weights.
    sin2 = sin4 = 0
    for v, w in product(u, repeat=2):
        weight = (u[v]*u[w])**2
        s = F(wedge(v, w)**2, R**4)
        sin2 += weight*s
        sin4 += weight*s*s
    check(Q == 2*sin2 and det2 == H*sin4, "wave crossings")
    check(fourth == 3*norm4-3*sum(a**4 for a in u.values()), "collinear overlap")
    # Average a fourth power of a directional Hessian over the frame angle.
    # First compute the squared output as a polynomial in the frame vector.
    directional = [Hs[0][0], {k: 2*z for k, z in Hs[0][1].items()}, Hs[1][1]]
    power = [{} for _ in range(5)]
    for i, x in enumerate(directional):
        for j, y in enumerate(directional):
            for k, a in conv(x, y).items():
                power[i+j][k] = power[i+j].get(k, 0)+a
    direct = sum(angular(8-i-j, i+j)*pair(x, y)
                 for i, x in enumerate(power) for j, y in enumerate(power))/R**8
    # By rotation set v=(1,0); (cos delta, sin delta) is rational here.
    col = angular(8, 0)
    predicted = col*fourth
    for v, w in product(u, repeat=2):
        cosine, sine = F(dot(v, w), R**2), F(wedge(v, w), R**2)
        avg = sum(comb(4, j)*cosine**(4-j)*sine**j*angular(8-j, j)
                  for j in range(5))
        predicted += (2 if m == "pairs" else 3)*(u[v]*u[w])**2*(avg-col)
    check(predicted == direct, "renormalized jet pairing count")
    return (len(u), F(fourth, norm4), Q/norm4, det2/norm4, direct/norm4)


def pair_mutation(m):
    finite_waves(5, None, m)


def main():
    print("PC-013960 | exact finite checks | stdlib")
    for fn, title in [(differential, "Fourier, conformal, connection and Jacobian identities"),
                      (resonance, "unit-circle division and 24 ordered jet assignments"),
                      (laws, "Gaussian contractions, density and mixed-mass identities")]:
        fn()
        print("PASS", title)
    print("PASS Gaussian Q = 1, squared Hessian determinant = 3/16")
    n0 = sample_weight()
    print(f"PASS four-sample normalization: {n0} < 10^20 b0 < {n0+1}")
    print("waves | directions | L4 | Q | det^2 | directional Hessian fourth")
    for radius, count in [(1, 1), (1, 2), (5, None), (25, None), (65, None)]:
        n, fourth, q, d, averaged = finite_waves(radius, count)
        print(f"R={radius} | {n} | {fourth} | {q} | {d} | {averaged}")
    tests = [
        (differential, "green-sign", "Fourier determinant"),
        (differential, "metric", "conformal divergence"),
        (differential, "curl", "line connection curvature"),
        (differential, "spin", "angular transport"),
        (differential, "jacobian", "crossing Jacobian"),
        (resonance, "stress", "pair selection"),
        (resonance, "Q-factor", "positive jet versus signed difference"),
        (laws, "mixed", "mixed Liouville mass"),
        (sample_weight, "samples", "four-sample Gaussian pairing"),
        (pair_mutation, "pairs", "renormalized jet pairing count"),
    ]
    for fn, mutation, expected in tests:
        try:
            fn(mutation)
        except Mismatch as exc:
            if str(exc) != expected:
                raise
            print(f"REJECT {mutation} | {expected}")
        else:
            raise Mismatch("surviving mutation: "+mutation)
    print(f"PASS {len(tests)}/{len(tests)} negative controls rejected")
    print("PASS finite checks only; analytic proofs require expert review")


if __name__ == "__main__":
    main()
