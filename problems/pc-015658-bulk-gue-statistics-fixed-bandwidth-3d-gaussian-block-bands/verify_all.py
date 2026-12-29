"""Exact algebra and constant certificates for PC-15658. Standard library only."""
from fractions import Fraction as F
from itertools import combinations, product


class FailedCheck(Exception):
    pass


def require(ok, label):
    if not ok:
        raise FailedCheck(label)


def equal(x, y, label):
    require(x == y, label)


# Sparse polynomials in commuting real variables over Q[i]. Index -1 is i.
# Powers of i are reduced during multiplication. Only constants are inverted.
class P:
    def __init__(self, x=0):
        if isinstance(x, dict):
            self.terms = {k: v for k, v in x.items() if v}
        elif isinstance(x, P):
            self.terms = x.terms
        elif isinstance(x, (int, F)):
            self.terms = {(): F(x)} if x else {}
        else:
            raise TypeError("nonexact input")

    def __eq__(self, other):
        return self.terms == P(other).terms

    def __neg__(self):
        return P({k: -c for k, c in self.terms.items()})

    def __add__(self, other):
        d = self.terms.copy()
        for k, c in P(other).terms.items():
            d[k] = d.get(k, 0) + c
        return P(d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        d = {}
        right = P(other).terms
        for a, c in self.terms.items():
            for b, e in right.items():
                k = tuple(sorted(a + b))
                z = c * e
                if k[:2] == (-1, -1):
                    k, z = k[2:], -z
                d[k] = d.get(k, 0) + z
        return P(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError("negative exponent")
        a = P(1)
        for _ in range(n):
            a = a * self
        return a

    def bar(self):
        return P({k: (-v if k[:1] == (-1,) else v)
                  for k, v in self.terms.items()})

    def real_number(self):
        if set(self.terms) - {()}:
            raise ValueError("expected a real rational constant")
        return self.terms.get((), F(0))

    def __truediv__(self, other):
        b = P(other)
        norm = (b * b.bar()).real_number()
        return self * b.bar() * (F(1) / norm)

    def __rtruediv__(self, other):
        return P(other) / self


def var(j):
    return P({(j,): F(1)})


i = var(-1)


def square(z):
    return P(z) * P(z).bar()


def adj(a):
    return [[P(z).bar() for z in row] for row in zip(*a)]


def diag(*entries):
    return [[P(z if j == k else 0) for k in range(len(entries))]
            for j, z in enumerate(entries)]


def eye(n):
    return diag(*([1] * n))


def herm(a, b, z):
    return [[P(a), P(z)], [P(z).bar(), P(b)]]


def mul(*args):
    a = args[0]
    for b in args[1:]:
        require(len(a[0]) == len(b), "matrix dimensions")
        a = [[sum((x * y for x, y in zip(row, col)), P())
              for col in zip(*b)] for row in a]
    return a


def add(a, b, scale=1):
    return [[P(x) + P(scale) * y for x, y in zip(u, v)]
            for u, v in zip(a, b)]


def times(a, z):
    return [[P(z) * x for x in row] for row in a]


def shift(a, z):
    return add(a, eye(len(a)), z)


def block(a, b, c, d):
    return [u + v for u, v in zip(a, b)] + [u + v for u, v in zip(c, d)]


def sub(a, rows, cols):
    return [[a[r][c] for c in cols] for r in rows]


def det(a):
    if len(a) == 1:
        return P(a[0][0])
    if len(a) == 2:
        return P(a[0][0]) * a[1][1] - P(a[0][1]) * a[1][0]
    return sum(((-1)**j * a[0][j] * det([r[:j] + r[j+1:] for r in a[1:]])
                for j in range(len(a))), P())


def adjugate(a):
    return [[a[1][1], -a[0][1]], [-a[1][0], a[0][0]]]


def inv(a):
    n = len(a)
    b = [[P(z) for z in row] + u for row, u in zip(a, eye(n))]
    for j in range(n):
        k = next(r for r in range(j, n) if b[r][j] != 0)
        b[j], b[k] = b[k], b[j]
        b[j] = [z / b[j][j] for z in b[j]]
        for r in range(n):
            if j != r:
                b[r] = [x - b[r][j] * y for x, y in zip(b[r], b[j])]
    return [r[n:] for r in b]


def form(a, x):
    return mul(adj(x), a, x)[0][0]


def vol(a):
    return det(shift(mul(a, a), 1))


def inertia(a):
    # Hermitian LDL* on examples with nonsingular leading minors.
    equal(a, adj(a), "Hermitian inertia input")
    nminus, old = 0, F(1)
    for j in range(1, len(a)+1):
        d = det(sub(a, range(j), range(j))).real_number()
        require(d != 0, "LDL pivot")
        nminus += (d / old < 0)
        old = d
    return nminus


def check_polynomials(mut=""):
    u, v, a, b, t, h, k, p, q, r, s, w = map(var, range(12))
    z = a + i*b
    V = herm(u, v, z)
    # Section 4. Polynomial certificate after clearing 1+u^2.
    g0 = 1 + u*u
    equal(g0 * vol(V),
          (g0*v - u*square(z))**2 + (g0 + square(z))**2,
          "reference determinant")
    equal(vol(V), 1+u*u+v*v+2*square(z)+(u*v-square(z))**2,
          "joint diagonal supremum")
    # Section 2. Complex Jacobian in the moving (a,w) basis.
    jac = [[p, 1, 0, 0], [h, 0, 0, 0], [q, 0, t, 0],
           [r, 0, 0, -t if mut != "real" else -1]]
    equal(det(jac), h*t*t, "complex volume element")
    line = [[p + i*q], [r + i*s]]
    rank = mul(line, adj(line))
    equal(det(add(V, rank, -t)), det(V)-t*form(adjugate(V), line),
          "second-energy root")
    # Exchange the two parameterizations in (8).
    equal(det(add(shift(V, i), rank, t)),
          det(shift(V, i)) + t*form(adjugate(shift(V, i)), line),
          "rank-one complex determinant")
    # Section 3. Cauchy inequality and exact inverse-square average.
    equal((1+h*h)*(p*p+q*q)-(p+h*q)**2, (h*p-q)**2,
          "angular square bound")
    den = p + (q-p)*w
    equal(den - w*(q-p), p, "derivative of w/(p*(p+(q-p)*w))")
    # Uniform-line substitution, w -> p*w/(q+(p-q)*w).
    equal(p*(q+(p-q)*w) - p*w*(p-q), p*q, "line measure Jacobian")
    # Section 4. General nonnormal resolvent, Z=X+iY.
    Y = herm(h, k, r+i*s)
    Z = add(herm(u, v, z), Y, i)
    M = add(diag(t, w), Z, -1)
    c = [[w-Z[1][1]], [Z[1][0]]]
    equal(mul(M, c), [[det(M)], [P()]], "Schur column")
    equal((c[0][0].bar()*det(M) - c[0][0]*det(M).bar())*i,
          2*form(Y, c), "imaginary part for first diagonal integral")
    for j, l in [(0, 1), (1, 0)]:
        y = Y[j][l].bar() if mut == "conjugate" else Y[j][l]
        equal(Y[j][j]*form(Y, c),
              square(Y[j][j]*c[j][0] + y*c[l][0]) + det(Y)*square(c[l][0]),
              "complex completion of squares")
    # Section 5. Rank-one term in (22), determinant in the b >= 2k branch.
    K = herm(k, h, z)
    equal(det(add(K, diag(t, 0))), det(K)+t*h, "pole determinant")
    equal(det(add(K, diag(-t, 0))) + t*h, k*h-square(z),
          "large residue determinant bound")
    equal(1-4*w*(1-w), (1-2*w)**2, "residue distance inequality")
    # A universal Cauchy-Binet certificate with independent complex columns.
    U = [[var(4*j)+i*var(4*j+1), var(4*j+2)+i*var(4*j+3)]
         for j in range(4)]
    equal(det(mul(adj(U), U)),
          sum(square(det([U[j], U[l]])) for j, l in combinations(range(4), 2)),
          "exterior-square normalization")


def cayley(X):
    return mul(shift(X, -i), inv(shift(X, i)))


def chart(V, A, X):
    return add(mul(A, inv(add(V, X, -1)), A), V, -1)


def check_chart(mut=""):
    # V and sqrt(I+V^2) from a rational unitary rotation.
    U = [[P(F(3, 5)), i*F(4, 5)], [i*F(4, 5), P(F(3, 5))]]
    equal(mul(U, adj(U)), eye(2), "unitary rotation")
    V = mul(U, diag(F(3, 4), -F(5, 12)), adj(U))
    A = mul(U, diag(F(5, 4), F(13, 12)), adj(U))
    equal(mul(A, A), shift(mul(V, V), 1), "chart positive square root")
    Dp = herm(5, 4, 2+i)
    for j in range(1, 7):
        X = herm(j, -j, 1+i*j)
        Y = herm(j+3, j+2, 2-i*j)
        require(mul(X, V) != mul(V, X), "noncommuting test")
        FX, FY = (chart(V, A, D) for D in (X, Y))
        R = inv(add(V, X, -1))
        # Invariance of the Hermitian Q representative, via trace/determinant.
        def rep(x, y):
            q1 = shift(times(inv(shift(mul(adj(cayley(x)), cayley(y)), -1)),
                             2*i), i)
            q2 = add(mul(shift(x, i), inv(add(y, x, -1)),
                         shift(x, i if mut == "sign" else -i)), x)
            equal(q1, q2, "Cayley relative phase")
            return (q1[0][0]+q1[1][1], det(q1))
        equal(rep(X, Y), rep(FX, FY), "invariance of angular law")
        L = mul(A, R)
        equal(vol(FX), vol(X)*square(det(L)), "chart denominator")
        equal(det(mul(L, Dp, adj(L)))*vol(X), det(Dp)*vol(FX),
              "invariant derivative ratio")
        equal(add(V, mul(A, inv(add(FX, V)), A), -1), X, "inverse chart")
        # Actual 4D real Jacobian obtained by applying the derivative to a basis.
        columns = []
        for E in (diag(1, 0), diag(0, 1), herm(0, 0, 1), herm(0, 0, i)):
            d = mul(L, E, adj(L))
            columns.append([d[0][0], d[1][1], (d[0][1]+d[1][0])/2,
                            (d[0][1]-d[1][0])/(2*i)])
        equal(det(columns)*vol(X)**2, vol(FX)**(1 if mut == "power" else 2),
              "matrix Cauchy volume")


def check_resolvents(mut=""):
    V = herm(-1, 2, 1+2*i)
    B = [[1+i, P(2)], [-i, 2-i], [P(3), i]]
    C = herm(5, 7, i)
    C = block(C, [[P(2)], [1+i]], [[P(2), 1-i]], [[P(9)]])
    H = block(V, adj(B), B, C)
    equal(H, adj(H), "test Hamiltonian")
    Pstar = eye(2) + [[P(), P()] for _ in range(3)]
    Pi = mul(Pstar, adj(Pstar))
    previous = None
    for t in (F(-1, 2), F(1, 4), F(3, 2), F(11, 3)):
        R = inv(shift(C, -t))
        D = shift(mul(adj(B), R, B), t)
        Dp = shift(mul(adj(B), R, R, B), 0 if mut == "derivative" else 1)
        G = inv(add(shift(H, -t), Pi, -i))
        Im = times(add(G, adj(G), -1), -i/2)
        L = mul(G, Pstar)
        equal(Im, mul(L, adj(L)), "absorbed inverse")
        e2 = sum(det(sub(Im, e, e)) for e in combinations(range(5), 2))
        equal(e2*vol(add(V, D, -1)), det(Dp), "rank-two absorption")
        # (8) at consecutive energies, with a non-real unit line.
        if previous is not None:
            x, X, Xp = previous
            a = [[P(F(3, 5))], [i*F(4, 5)]]
            w = [[i*F(4, 5)], [P(F(3, 5))]]
            delta = add(D, X, -1)
            b = mul(inv(delta), a)
            tau = 1/form(inv(delta), a)
            Vx = add(X, mul(a, adj(a)), tau)
            Hx = block(Vx, adj(B), B, C)
            u = w + times(mul(inv(shift(C, -x)), B, w), -1)
            v = b + times(mul(R, B, b), -1)
            zero = [[P()] for _ in range(5)]
            equal(mul(shift(Hx, -x), u), zero, "first eigen-equation")
            equal(mul(shift(Hx, -t), v), zero, "second eigen-equation")
            equal(mul(adj(u), v)[0][0], 0, "orthogonal eigenvectors")
            norm_u, norm_v = (mul(adj(z), z)[0][0] for z in (u, v))
            equal(norm_u, form(Xp, w), "Schur eigenvector norm")
            area = square(det([[w[j][0], b[j][0]] for j in range(2)]))
            rate = square(mul(adj(a), b)[0][0])/norm_v
            require(rate.real_number() > 0, "non-flat second sheet")
            equal(area/(norm_u*norm_v)*form(Xp, w), rate, "area cancellation")
            Jx = mul(inv(shift(H, -x)), Pstar)
            Jy = mul(inv(shift(H, -t)), Pstar)
            diff = add(mul(adj(Pstar), Jy), mul(adj(Pstar), Jx), -1)
            equal(diff, times(mul(adj(Jx), Jy), t-x), "two-energy Gram matrix")
            lhs = square(det(diff))
            rhs = (t-x)**4*det(mul(adj(Jx), Jx))*det(mul(adj(Jy), Jy))
            require(lhs.real_number() <= rhs.real_number(), "exterior Schwarz")
        previous = (t, D, Dp)


def check_bounds(mut=""):
    # Exact endpoint bounds in the proof. Distances are in units of delta.
    M = 200
    grid_radius = F(1, 8 if mut == "box" else 16)
    coverage = 1 - 3*(2*grid_radius)*2*F(1, 2)
    require(coverage*16*F(1, 10**4) >= F(1, 1000), "reference box mass")
    require(3 + 10/grid_radius <= M, "reference chart norm")
    # With pi < 4, both bounds below hold for q >= 2 by monotonicity.
    require(2*4*(1+F(1, 2)) <= 12 and 4*F(3, 4) <= 12,
            "angular integral bounds")
    require(F(5, 4)**2 <= 2 and F(7, 2)**2 <= 16, "exterior pole ratios")
    Kmax = 2*2*2*M
    residue_max = 2*2*M
    Rmax = M + 2*residue_max + Kmax
    end = M + Rmax
    equal((Kmax, residue_max, Rmax, end), (8*M, 4*M, 17*M, 18*M),
          "increment constants")
    factor = (32 if mut == "segment" else 40)*M
    require(F(2, factor) <= F(1, end), "integration segment fits")
    equal(Rmax + factor, 57*M, "norm on integration segment")
    equal(factor-F(factor, 2), 20*M, "integrated inverse square")
    # If b < 2k, then kappa/delta <= k/2 and both exterior
    # endpoints are at distance >= 2 delta from s.
    require(F(2, 4)*(F(1, 2)+F(1, 2)) <= F(1, 2), "residual pole loss")
    exterior = Rmax + 2*16*Kmax + residue_max//2
    equal(exterior, 275*M, "exterior norm")
    # Cone lower bound (sqrt(63)-1)^2/64 > 5/8 by rational squaring.
    margin = 64 - 64*F(5, 8)
    require(margin > 0 and margin**2 > 4*63, "cone margin")
    upper = F(1, 6 if mut == "cone" else 16)
    require(F(1, 32) < upper < F(5, 8)-F(1, 2), "inertia cone interval")
    gap = 16*M - Kmax*upper
    Tminorm = exterior+24*M
    equal(Tminorm, 299*M, "translated chart bound")
    # A dimension-free lower bound on g-mass / k, using pi > 3.
    mass = (3*gap**2 * (upper-F(1, 32)) * (8*M) * F(1, 64)
            / (1+Tminorm**2)**4)
    require(mass > F(1, 10**42), "positive chart mass")
    # The three alternatives of (17) need only a numerical constant.
    bound = max(1000, 24*(1+M)**2*(1+M*M)**2,
                24*(1+M)*F((1+(57*M)**2)**2, 10*M),
                24*(1+M)/mass)
    require(bound < 10**46, "explicit constant in (17)")
    # Section 7.1. In these ratios the factors m and d_infty cancel.
    one_compression = F(2*14, 224)
    bad = F(2, 16) + 2*one_compression + F(1, 8)
    equal(1-bad, F(1, 2), "two-energy lower-bound event")


def check_cancellation(mut=""):
    # x=10, y=11, one small-residue pole s between them. The other
    # eigenvalues of H(V0) are 0 and far, both outside U=[6,15].
    x, y, s = F(10), F(11), F(31, 3)
    v, coupling = F(3, 4), F(1, 4)
    c = s - coupling**2/(s-v)
    far = v+c-s
    V0, A = diag(v, 0), diag(F(5, 4), 1)
    B, C = [[P(coupling), P(0)]], [[P(c)]]
    H0 = block(V0, adj(B), B, C)
    equal(det(shift(H0, -s)), 0, "inner pole")
    equal(det(shift(H0, -far)), 0, "outer pole")
    require(far < 6 and x < s < y, "isolated pole")
    kap = (1+v*v)*(v-far)/(s-far)
    background = 1+v*v-kap
    k = background*(1/(far-y)-1/(far-x))
    h = 1/x-1/y
    b = kap*(1/(s-x)+1/(y-s))
    require(0 < h < k and 0 < b < 2*k, "cancellation regime")

    def ft(t):
        G = sub(inv(shift(H0, -t)), [0, 1], [0, 1])
        ans = add(mul(A, G, A), V0, -1)
        equal(ans, diag(-v+kap/(s-t)+background/(far-t), -1/t),
              "rational residue expansion")
        return ans

    equal(add(ft(y), ft(x), -1), diag(k-b, h), "pole increment")
    lo, hi = x-2, y+2
    fm, fp = ft(lo), ft(hi)
    T = add(fm, diag(k/24, 4000))
    Vnew = add(V0, mul(A, inv(add(T, V0)), A), 1 if mut == "inertia" else -1)
    Hnew = block(Vnew, adj(B), B, C)

    def count(H):
        return inertia(shift(H, -hi)) - inertia(shift(H, -lo))

    equal(count(H0), 1, "reference count")
    increase = inertia(add(T, fp, -1)) - inertia(add(T, fm, -1))
    equal(increase, 1, "transverse crossing")
    equal(count(Hnew), count(H0)+increase, "augmented inertia identity")
    equal(count(Hnew), 2, "two poles in enlarged interval")


def check_band(mut=""):
    # Enumerate the periodic face graph, including L=3. No large matrices.
    for L, W in product((3, 4, 5), (1, 2, 3)):
        m = W**3
        n = m*L**3
        blocks = list(product(range(L), repeat=3))
        faces = sum(sum(min(abs(a-b), L-abs(a-b)) for a, b in zip(p, q)) == 1
                    for p, q in combinations(blocks, 2))
        edges = len(blocks)*m*(m-1)//2 + faces*m*m
        equal(edges, n*(7*m-1)//2, "periodic edge count")
        normalizer = F(n-1, 7*m-1) * (2 if mut == "ordered" else 1)
        equal(normalizer*edges, n*(n-1)//2, "Haar area normalization")
        for gamma in (F(1, 2), F(1), F(7, 4)):
            d0 = 1/(m*(1+6*gamma**2))
            equal(m*d0 + 2*faces*m*gamma**2*d0/len(blocks), 1, "row sum")
    # Exact integral of (s-t)^2 on the unit square by monomials.
    integral = 2*F(1, 3)-2*F(1, 2)**2
    equal(integral, F(1, 6), "ordered pair integral")
    equal(integral/2, F(1, 12), "unordered threshold constant")
    # The nonzero path cofactor in section 6, for representative lengths.
    previous, current = 1, 4
    for n in range(1, 10):
        path = [[P(4 if j == k else int(abs(j-k) == 1))
                 for k in range(n)] for j in range(n)]
        equal(inv(path)[0][-1], F((-1)**(n-1), current), "end-to-end inverse")
        previous, current = current, 4*current-previous
    # Consecutive combinatorial factors used in the factorial moment induction.
    for n, j in product(range(1, 16), range(1, 18)):
        def falling(a, b):
            z = 1
            for u in range(b):
                z *= a-u
            return z
        for minor in (n-1, n, n+1):
            require(falling(n, j) <= n*falling(minor, j-1),
                    "interlacing factorial bound")


def main():
    print("PC-15658 | exact polynomial and rational certificates")
    checks = [
        (check_polynomials, "symbolic Jacobians, determinant identities, squares"),
        (check_chart, "six noncommuting Cayley and volume transformations"),
        (check_resolvents, "rank-two absorption, two-energy roots and areas"),
        (check_bounds, "case constants, cone mass and bound 10^46 in (17)"),
        (check_cancellation, "one-pole cancellation, inertia count 1 -> 2"),
        (check_band, "nine periodic graphs, normalization, path cofactors"),
    ]
    for test, label in checks:
        test()
        print("PASS | " + label)
    controls = [
        (check_polynomials, "real", "complex volume element"),
        (check_polynomials, "conjugate", "complex completion of squares"),
        (check_chart, "sign", "Cayley relative phase"),
        (check_chart, "power", "matrix Cauchy volume"),
        (check_resolvents, "derivative", "rank-two absorption"),
        (check_bounds, "box", "reference box mass"),
        (check_bounds, "segment", "integration segment fits"),
        (check_bounds, "cone", "inertia cone interval"),
        (check_cancellation, "inertia", "augmented inertia identity"),
        (check_band, "ordered", "Haar area normalization"),
    ]
    for test, mutation, expected in controls:
        try:
            test(mutation)
        except FailedCheck as error:
            equal(str(error), expected, "wrong failure for " + mutation)
            print("EXPECTED FAIL | " + mutation + " | " + expected)
        else:
            raise FailedCheck("undetected mutation " + mutation)
    print("PASS | 6 certificate groups, 10 negative controls rejected")
    print("Scope | finite algebra and constants, analytic arguments in proof.md")


if __name__ == "__main__":
    main()

