"""Exact algebraic audits for PC-15248. Standard library only. No simulation.

Everything is in Q or Q[i].  The negative controls rerun the same tests with
one specified corruption and must fail at the intended mathematical check.
"""
from fractions import Fraction as Q
from math import factorial
from itertools import permutations, product


class Mismatch(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Mismatch(label)


class C:
    """Gaussian rational."""
    __slots__ = ("x", "y")

    def __init__(self, x=0, y=0):
        self.x, self.y = Q(x), Q(y)

    def __bool__(self):
        return bool(self.x or self.y)

    def __eq__(self, other):
        a = rat(other)
        return self.x == a.x and self.y == a.y

    def __neg__(self):
        return C(-self.x, -self.y)

    def __add__(self, other):
        a = rat(other)
        return C(self.x+a.x, self.y+a.y)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        a = rat(other)
        return C(self.x*a.x-self.y*a.y, self.x*a.y+self.y*a.x)

    __rmul__ = __mul__

    def __truediv__(self, other):
        a = rat(other)
        p = self * a.star()
        return C(p.x/a.sq(), p.y/a.sq())

    def star(self):
        return C(self.x, -self.y)

    def sq(self):
        return self.x*self.x + self.y*self.y


def rat(a):
    return a if isinstance(a, C) else C(a)


I = C(0, 1)


def mat(n, fn, m=None):
    return [[rat(fn(i, j)) for j in range(m if m is not None else n)]
            for i in range(n)]


def diag(values):
    return mat(len(values), lambda i, j: values[i] if i == j else 0)


def eye(n, a=1):
    return diag([a]*n)


def star(a):
    return [[x.star() for x in col] for col in zip(*a)]


def add(a, b):
    check((len(a), len(a[0])) == (len(b), len(b[0])), "matrix sum shape")
    return mat(len(a), lambda i, j: a[i][j]+b[i][j], len(a[0]))


def mul(a, *seq):
    for b in seq:
        check(len(a[0]) == len(b), "matrix product shape")
        cols = list(zip(*b))
        a = [[sum((u*v for u, v in zip(row, col) if u and v), C())
              for col in cols] for row in a]
    return a


def scale(t, a):
    return [[x*t for x in row] for row in a]


def block(a, b, c, d):
    return [x+y for x, y in zip(a, b)] + [x+y for x, y in zip(c, d)]


def kron(a, b):
    return [[u*v for u in r for v in s] for r in a for s in b]


def tr(a):
    return sum((r[i] for i, r in enumerate(a)), C())


def hs2(a):
    return sum(v.sq() for row in a for v in row)


def eliminate(a):
    n = len(a)
    b = [r[:] + s for r, s in zip(a, eye(n))]
    d = C(1)
    for j in range(n):
        k = next((i for i in range(j, n) if b[i][j]), None)
        if k is None:
            return C(), None
        if k != j:
            b[k], b[j] = b[j], b[k]
            d = -d
        pivot = b[j][j]
        d = d*pivot
        b[j] = [x/pivot for x in b[j]]
        for i in range(n):
            if i != j and b[i][j]:
                u = b[i][j]
                b[i] = [x-u*y for x, y in zip(b[i], b[j])]
    return d, [r[n:] for r in b]


def inv(a):
    d, b = eliminate(a)
    check(bool(d), "invertibility")
    return b


def det(a):
    return eliminate(a)[0]


def kernel(n, r):
    # r = exp(-theta), W^2 = r/(1-r)^2. Sites start at zero here.
    def entry(i, j):
        i, j = sorted((i, j))
        return ((1-r)/(1+r)*r**(j-i)*(1+r**(2*i+1)) *
                (1+r**(2*n-1-2*j))/(1-r**(2*n)))
    return mat(n, entry)


def path_test(change=""):
    for n, r in product((2, 3, 6, 9), (Q(1, 2), Q(3, 5), Q(11, 13))):
        u = r/(1-r)**2
        def precision(i, j):
            degree = 2 if 0 < i < n-1 else 1
            if change == "endpoint" and i == 0:
                degree += 1
            return 1+degree*u if i == j else (-u if abs(i-j) == 1 else 0)
        p = kernel(n, r)
        check(mul(mat(n, precision), p) == eye(n), "Neumann inverse")
        low = p[0][-1].x
        check(min(x.x for row in p for x in row) == low, "opposite corners")
        t = n*low*Q(3 if change == "floor" else 1, 2)
        check(all(x.x >= t/n for row in p for x in row), "residual variance")
        check(all(sum(row) == 1 for row in p), "row stochasticity")


def stability_test(change=""):
    # Prescribe y, z and v, then infer eta from the scalar equation.
    for z, y, v in [(C(Q(3, 5), Q(1, 4)), Q(1), Q(9, 10)),
                    (C(0, Q(1, 5)), Q(6, 5), Q(5, 6)),
                    (C(), Q(5, 4), Q(7, 8))]:
        u = 1/(y*y+z.sq())
        m = y*u
        eta = y-v*m
        check(eta > 0, "regularization sign")
        M = [[I*m, -z*u], [-z.star()*u, I*m]]
        D = [[-I*eta, -z], [-z.star(), -I*eta]]
        def swap(x):
            return diag([v*x[1][1], v*x[0][0]])
        check(mul(add(D, scale(-1, swap(M))), M) == eye(2), "Dyson inverse")
        cp = z.sq()*u*u + (1 if change == "mode" else -1)*m*m
        for sign, c in [(1, cp), (-1, u)]:
            out = mul(M, swap(diag([1, sign])), M)
            check(out[0][0] == v*c and out[1][1] == sign*v*c, "mode splitting")
        e = mat(2, lambda i, j: int((i, j) == (0, 1)))
        a = -I*m*z.star()*u/(1-v*cp)
        q = mul(M, add(e, diag([v*a, v*a])), M)
        check(q[0][0] == q[1][1] == a, "constant diagonal")
        check(-q[0][1] == m*m*(1+2*v*z.sq()*u*u/(1-v*cp)), "alpha formula")


def sample():
    return [[C(2, 1), C(0, 3), C(-2)],
            [C(1), C(1, -1), C(3, 1)],
            [C(0, 1), C(-2, -1), C(0, 2)]]


def hermitization(a, eta):
    n = len(a)
    d = eye(n, -I*eta)
    return inv(block(d, a, star(a), d))


def contractions(change=""):
    n = 3
    p = kernel(n, Q(2, 3))
    s = add(p, mat(n, lambda i, j: -p[0][-1]/2))
    g = hermitization(sample(), Q(4, 5))
    def sigma(b):
        return diag([sum(s[i][j]*b[j+(1-a)*n][j+(1-a)*n] for j in range(n))
                     for a in (0, 1) for i in range(n)])
    for a in (0, 1):
        e = mat(2*n, lambda i, j: int(i//n == a and j//n != a and i%n == j%n))
        q = mul(g, e, g)
        # Direct contraction over the two real directions of each entry.
        r1, r2 = eye(2*n, 0), eye(2*n, 0)
        for i, j, b in product(range(n), range(n), (C(1), I)):
            h = mat(2*n, lambda l, r: b if (l, r) == (i, j+n) else
                    (b.star() if (l, r) == (j+n, i) else 0))
            r1 = add(r1, scale(s[i][j]/2, mul(h, g, h, g)))
            r2 = add(r2, scale(s[i][j]/2,
                              add(mul(h, g, h, q), mul(h, q, h, g))))
        check(r1 == mul(sigma(g), g), "one resolvent contraction")
        formula = mul(sigma(g), q)
        if change != "prefix":
            formula = add(formula, mul(sigma(q), g))
        check(r2 == formula, "two resolvent contraction")


def resolvent_test(change=""):
    a = sample()
    n = len(a)
    # Rational unitary rotation of the line before taking the minor.
    u = [[C(Q(3, 5)), I*Q(4, 5), C()],
         [I*Q(4, 5), C(Q(3, 5)), C()],
         [C(), C(), C(1)]]
    check(mul(star(u), u) == eye(n), "unitary chart")
    for eta, shift in [(Q(1, 3), C(Q(1, 2), Q(1, 7))), (Q(5, 4), C(0, 1))]:
        b = add(a, eye(n, -shift))
        g = hermitization(b, eta)
        x = eye(n, eta*eta)
        right = add(x, mul(star(b), b))
        r = inv(right)
        j = inv(add(x, mul(b, star(b))))
        e = block(eye(n, 0), eye(n), eye(n, 0), eye(n, 0))
        alpha_n = tr(mul(j, r))*eta*eta
        check(-tr(mul(g, e, g, star(e))) == alpha_n, "mixed quadratic trace")
        check(tr(mul(g, e, g)) == 2*I*eta*tr(mul(r, r, star(b))), "shift trace")
        for f in (e, star(e)):
            target = tr(mul(r, r)) if change == "ward" else tr(mul(j, r))
            check(hs2(mul(g, f, g)) == target, "Hilbert-Schmidt identity")
        # Wirtinger derivative: compare differentiating J,R and the resolvents.
        derivative = eta*eta*tr(add(mul(j, star(b), j, r), mul(j, r, star(b), r)))
        check(derivative == -2*tr(mul(g, e, g, e, g, star(e))), "mixed cubic trace")
        small = [row[1:] for row in mul(star(u), b, u)[1:]]
        ratio = det(add(eye(n-1, eta*eta), mul(star(small), small)))/det(right)
        def marked(h):
            return mul(star(u), h, u)[0][0]
        rhs = eta*eta*marked(j)*marked(r)
        if change != "minor":
            rhs += marked(mul(b, r)).sq()
        check(rhs == ratio, "complementary minor")


def parity(perm):
    return (-1)**sum(x > y for i, x in enumerate(perm) for y in perm[i+1:])


def ordinary_moment(b, shifts, var):
    # Expand prod det(B + Y - d) as a holomorphic polynomial. Use orthogonality
    # of distinct monomials under the independent complex Gaussian measure.
    m = len(b)
    coeff = {(0,)*(m*m): C(1)}
    for d in shifts:
        base = add(b, eye(m, -d))
        nxt = {}
        for perm in permutations(range(m)):
            for mask in range(1 << m):
                term = C(parity(perm))
                power = [0]*(m*m)
                for i, j in enumerate(perm):
                    if mask >> i & 1:
                        power[m*i+j] += 1
                    else:
                        term = term*base[i][j]
                if not term:
                    continue
                for old, c in coeff.items():
                    idx = tuple(a+h for a, h in zip(old, power))
                    nxt[idx] = nxt.get(idx, C()) + c*term
        coeff = nxt
    total = Q(0)
    for idx, c in coeff.items():
        value = c.sq()*var**sum(idx)
        for j in idx:
            value *= factorial(j)
        total += value
    return total


def dual_moment(b, shifts, var, change):
    # Direct signed determinant from (15), expanding one row at a time.
    # Labels +/- j represent X_j or its conjugate, zero a constant.
    m, k = len(b), len(shifts)
    length = m*k
    rows = [[] for _ in range(2*length)]
    for r, i in product(range(k), range(m)):
        a = m*r+i
        for s in range(k):
            col = m*s+i
            rows[a].append((col, -I, 1+r*k+s))
            label = 1+s*k+r if change != "adjoint" else 1+r*k+s
            rows[length+a].append((length+col, -I, -label))
        for j in range(m):
            value = b[i][j] - (shifts[r] if i == j else 0)
            if value:
                col = m*r+j
                rows[a].append((length+col, value, 0))
                rows[length+col].append((a, value.star(), 0))

    powers = [0]*(k*k+1)

    def expand(row, used):
        if row == 2*length:
            return C(int(not any(powers)))
        total = C()
        for col, value, label in rows[row]:
            if used >> col & 1:
                continue
            if label < 0 and powers[-label] == 0:
                continue
            # All X entries occur before all conjugates. On matching a
            # conjugate, count the remaining Wick choices at this label.
            if label > 0:
                powers[label] += 1
            if label < 0:
                value = value*(var*powers[-label])
                powers[-label] -= 1
            sign = (-1)**bin(used >> (col+1)).count("1")
            term = expand(row+1, used | (1 << col))
            if term:
                total += term*value*sign
            if label:
                powers[abs(label)] += -1 if label > 0 else 1
        return total
    return expand(0, 0)*((-1)**length if change != "dual_sign" else 1)


def dual_test(change=""):
    shifts = [C(1, -1), C(Q(1, 2), Q(2, 3)), C(-2)]
    for m, k in ((1, 3), (3, 1), (2, 2), (2, 3)):
        b = [row[:m] for row in sample()[:m]]
        var = Q(2, 5)
        lhs = ordinary_moment(b, shifts[:k], var)
        rhs = dual_moment(b, shifts[:k], var, change)
        check(lhs == rhs and lhs > 0, "complex Wick duality")


def polar_test(change=""):
    b = [row[:2] for row in sample()[:2]]
    v = [[C(Q(3, 5)), I*Q(4, 5)], [I*Q(4, 5), C(Q(3, 5))]]
    d = diag([C(2, 1), C(-1, 3)])
    root = [[C(2), C(Q(1, 2), Q(1, 3))], [C(Q(1, 2), -Q(1, 3)), C(1)]]
    x = mul(root, v)
    s = mul(root, root)
    a = add(kron(eye(2), b), scale(-1, kron(d, eye(2))))
    top = kron(scale(-I, x), eye(2))
    bottom = kron(scale(-I, star(x)), eye(2))
    w = block(top, a, star(a), bottom)
    r = kron(scale(-I, root), eye(2))
    right_shift = mul(v, star(d), star(v)) if change != "polar" else star(d)
    c = add(kron(eye(2), star(b)), scale(-1, kron(right_shift, eye(2))))
    check(det(w) == det(block(r, a, c, r)), "polar rotation")
    upper = add(mul(a, star(a)), kron(s, eye(2)))
    lower = add(mul(star(a), a), kron(mul(star(v), s, v), eye(2)))
    bound = det(upper)*det(lower)
    check(bound.y == 0 and det(w).sq() <= bound.x, "Fischer bound")
    # Compare the angular quadratic log coefficient from the doubled
    # determinant to the k by k trace including the subtraction at identity.
    eta = Q(3, 4)
    g = hermitization(b, eta)
    lifted = mat(8, lambda i, j: g[2*(i//4)+i%2][2*(j//4)+j%2]
                 if (i//2)%2 == (j//2)%2 else 0)

    def second(t):
        p = block(eye(4, 0), kron(d, eye(2)), kron(t, eye(2)), eye(4, 0))
        return -tr(mul(lifted, p, lifted, p))/2

    j = inv(add(eye(2, eta*eta), mul(b, star(b))))
    h = inv(add(eye(2, eta*eta), mul(star(b), b)))
    coeff = eta*eta*tr(mul(j, h))
    angular = tr(mul(d, add(right_shift, scale(-1, star(d)))))
    check(second(right_shift)-second(star(d)) == coeff*angular, "angular quadratic")


def tilt_test(change=""):
    # Inverse covariance for a noncommuting Hermitian tilt, and both
    # Loewner bounds checked by principal minors for this example.
    h = [[C(2), I], [-I, C(-1)]]
    root = diag([Q(1, 2), Q(1, 3)])
    cov = mul(root, root)
    for lam in (Q(-1, 4), Q(1, 3)):
        b = mul(root, h, root)
        factor = add(eye(2), scale(lam if change == "tilt" else -lam, b))
        tilted = mul(root, inv(factor), root)
        check(inv(tilted) == add(inv(cov), scale(-lam, h)), "tilted precision")
        check(det(tilted)*det(factor) == det(cov), "tilt determinant")
        for a in (add(tilted, scale(-Q(2, 3), cov)),
                  add(scale(2, cov), scale(-1, tilted))):
            check(a == star(a) and a[0][0].x > 0 and det(a).x > 0,
                  "tilt comparability")
    # For U=sum c_i e_i with iid unit exponentials, check the Laplace
    # transform of E[e_j ; U in du] by both differentiation and adding
    # an independent exponential. Exact checks at rational arguments.
    for s, idx in product((Q(0), Q(1, 5), Q(11, 4)), range(3)):
        weights = [Q(2, 9), Q(1, 3), Q(4, 9)]
        transform = Q(1)
        for a in weights:
            transform /= 1+s*a
        derivative = Q(1)
        for j, a in enumerate(weights):
            derivative /= (1+s*a)**(1+int(j == idx))
        convolution = transform/(1+s*weights[idx])
        if change == "bias":
            convolution = transform
        check(derivative == convolution, "size biased exponential")


def exponents(change=""):
    # Coefficients of [1,k,k^2] as rational vectors. The component rows
    # below correspond to n,t,h,alpha and pi after taking out pi^(-k).
    k, ell, square = (0, 1, 0), (0, -Q(1, 2), Q(1, 2)), (0, 0, 1)
    def lin(*terms):
        return tuple(sum(a*p[i] for a, p in terms) for i in range(3))
    count = lin((1, ell), (0 if change == "flag" else 1, k))
    half = Q(1, 2)
    zero = (0, 0, 0)
    check(lin((-1, k), (-1, ell), (half, k), (1, square),
              (-half, square)) == zero, "power of n")
    check(lin((-1, k), (2, count), (-1, square)) == zero, "flag multiplicity")
    check(lin((-half, k), (1, count), (-half, square)) == zero, "power of h")
    check(lin((1, count), (-1, ell)) == k, "power after HCIZ")
    check(lin((-half, k), (-1, ell), (half, k), (1, ell)) == zero,
          "angular normalization")
    # Count the actual occurrences of Q_j/Q_(j-1) by telescoping.
    for order in range(1, 10):
        hits = [sum(i <= j for i in range(1, order+1)) for j in range(1, order+1)]
        check(sum(hits)*2 == order*(order+1), "telescoping")
        check([h for h in hits] == list(range(1, order+1)), "ordered flag")
    # Exact powers n^a t^b L^c with t = L^(1/4) q / sqrt(n), 1 << q <= L^(3/4).
    # Entries use a positive n power margin for factors n^o(1) in (6).
    margins = [
        (Q(-2)+Q(1, 8), -3, 0),   # bias relative to the continuity radius
        (-2, -Q(7, 2), 0),        # two-resolvent covariance
        (-1, -Q(3, 2), Q(3, 2)),     # first gradient at Gaussian tail scale
        (-1, -2, half),          # second gradient at fixed eta in L^4
        (-half, -half, 0),       # radial scale divided by x
        (-half, -1, 0),          # cubic and mixed terms
        (-1, -2, 0),             # fourth and higher terms
    ]
    for a, b, c in margins:
        npow, lpow = a-b*half, c+b*Q(1, 4)
        check(npow < 0 or (npow == 0 and b < 0 and lpow <= 0), "scale margin")


def main():
    audits = [
        ("12 reflected kernels, row sums and variance floors", path_test),
        ("Dyson equation, mode splitting and constant response", stability_test),
        ("Gaussian contractions in both orientations", contractions),
        ("Ward, shift, cubic and compression identities", resolvent_test),
        ("independent Wick expansions for (m,k)=(1,3),(3,1),(2,2),(2,3)", dual_test),
        ("polar rotation, Fischer bound and angular coefficient", polar_test),
        ("sphere tilt and size biased exponential convolution", tilt_test),
        ("symbolic prefactor cancellation and seven scale margins", exponents),
    ]
    controls = [
        (path_test, "endpoint", "Neumann inverse"),
        (path_test, "floor", "residual variance"),
        (stability_test, "mode", "mode splitting"),
        (contractions, "prefix", "two resolvent contraction"),
        (resolvent_test, "ward", "Hilbert-Schmidt identity"),
        (resolvent_test, "minor", "complementary minor"),
        (dual_test, "dual_sign", "complex Wick duality"),
        (dual_test, "adjoint", "complex Wick duality"),
        (polar_test, "polar", "polar rotation"),
        (tilt_test, "tilt", "tilted precision"),
        (tilt_test, "bias", "size biased exponential"),
        (exponents, "flag", "flag multiplicity"),
    ]
    print("PC-15248 | exact finite checks over Q and Q[i]")
    for label, fn in audits:
        fn()
        print("PASS", label)
    for fn, change, expected in controls:
        try:
            fn(change)
        except Mismatch as exc:
            if str(exc) != expected:
                raise
            print("REJECT", change, "|", expected)
        else:
            raise Mismatch("mutation survived: " + change)
    print("PASS", len(audits), "audit groups and", len(controls), "expected rejections")
    print("The analytic limits are proved in proof.md.")


if __name__ == "__main__":
    main()
