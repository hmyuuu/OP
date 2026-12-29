"""Finite exact certificates for the PC-14874 partial result. Python standard library."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


class Failure(Exception):
    pass


def check(test, name):
    if not test:
        raise Failure(name)


# Exact arithmetic in Q[i].  No binary floating point is used.
class Q:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)

    def __eq__(self, other):
        z = rational(other)
        return self.a == z.a and self.b == z.b

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __add__(self, z):
        z = rational(z)
        return Q(self.a + z.a, self.b + z.b)

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return (-self) + z

    def __mul__(self, z):
        z = rational(z)
        return Q(self.a*z.a - self.b*z.b, self.a*z.b + self.b*z.a)

    __rmul__ = __mul__

    def bar(self):
        return Q(self.a, -self.b)

    def square_norm(self):
        return self.a*self.a + self.b*self.b

    def __truediv__(self, z):
        z = rational(z)
        return (self*z.bar()) * (1/z.square_norm())


def rational(x):
    return x if isinstance(x, Q) else Q(x)


def mat(n, f):
    return [[rational(f(i, j)) for j in range(n)] for i in range(n)]


def diagonal(v):
    return mat(len(v), lambda i, j: v[i] if i == j else 0)


def add(a, b):
    return mat(len(a), lambda i, j: a[i][j] + b[i][j])


def scale(c, a):
    return mat(len(a), lambda i, j: a[i][j]*c)


def mul(a, b, *rest):
    n = len(a)
    rows = [[(k, x) for k, x in enumerate(row) if x != 0] for row in a]
    out = mat(n, lambda i, j: sum((x*b[k][j] for k, x in rows[i]), Q()))
    return mul(out, *rest) if rest else out


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def inverse(a):
    n = len(a)
    aug = [row[:] + [Q(i == j) for j in range(n)] for i, row in enumerate(a)]
    for k in range(n):
        pivot = next(i for i in range(k, n) if aug[i][k] != 0)
        aug[k], aug[pivot] = aug[pivot], aug[k]
        q = aug[k][k]
        aug[k] = [x/q for x in aug[k]]
        for i in range(n):
            if i != k:
                d = aug[i][k]
                aug[i] = [x-d*y for x, y in zip(aug[i], aug[k])]
    return [row[n:] for row in aug]


def apply(a, v):
    return [sum(x*y for x, y in zip(row, v)) for row in a]


def hs_square(a):
    return sum(x.square_norm() for row in a for x in row)


def torus():
    # 3 by 3 torus, W=1. Alternating edge changes on a plaquette.
    n = 9
    def dist(i, j):
        return int(i//3 != j//3) + int(i % 3 != j % 3)
    s = mat(n, lambda i, j: F(int(dist(i, j) <= 1), 5))
    for i, j, w in [(0, 1, 1), (1, 4, -1), (4, 3, 1), (3, 0, -1)]:
        s[i][j] = s[j][i] = s[i][j] + F(w, 30)
    h = mat(n, lambda i, j: F((3*min(i, j)+5*max(i, j)+2) % 11-5, 9)
            if dist(i, j) <= 1 else 0)
    for i, j in product(range(n), repeat=2):
        check(s[i][j] == s[j][i] and (s[i][j].a > 0) == (dist(i, j) <= 1),
              "torus support")
    check(all(sum(row) == 1 for row in s), "row normalization")
    ss = mul(s, s)
    check(all(ss[i][j].a >= s[i][j].a/5 for i, j in product(range(n), repeat=2)),
          "overlap")
    return s, h


def delta(n, i, j):
    return mat(n, lambda k, l: int((k, l) in ((i, j), (j, i))))


def one_cut(g, d):
    return scale(-1, mul(g, d, g))


def matrix_checks(fault=""):
    s, h = torus()
    n = len(h)
    ids = range(n)
    eye = diagonal([1]*n)
    eta = F(8, 15)
    a = [Q(F(5 if i in (0, 1, 3, 4) else -4, 40)) for i in ids]
    A = diagonal(a)
    check(sum(a) == 0 and sum(abs(x.a) for x in a) == 1, "test norms")
    zdata = {}
    for e, sign in product((1, -1), repeat=2):
        m = Q(F(e, 3), F(2*sign, 3))
        z = -m-Q(1)/m
        check(z.b == eta*sign and m*m+z*m+1 == 0, "semicircle relation")
        hz = add(h, scale(-z, eye))
        G = inverse(hz)
        check(mul(G, hz) == eye, "resolvent inverse")
        keep = [i for i in ids if i != 1]
        minor = inverse([[hz[i][j] for j in keep] for i in keep])
        sign_minor = 1 if fault == "minor sign" else -1
        check(minor == [[G[i][j]+sign_minor*G[i][1]*G[1][j]/G[1][1]
                         for j in keep] for i in keep], "rank-one minor identity")
        R = scale(eta, G)
        imag = mat(n, lambda i, j: sign*R[i][j].b)
        adj = mat(n, lambda i, j: R[j][i].bar())
        check(mul(adj, R) == imag, "Ward identity")
        zdata[e, sign] = (m, G, R, imag)
    signed_sum = Q()
    count = 0
    for u, v in product((1, -1), repeat=2):
        m, G, R, U = zdata[1, u]
        w, T, V, W = zdata[-1, v]
        C = mul(R, A, V)
        P = trace(mul(U, A, W, A))
        check(P == hs_square(C) and P.a > 0, "positive trace")
        FA = trace(mul(C, A))
        signed_sum += FA*F(-u*v, 4)
        inv = inverse(add(eye, scale(-m*w, s)))
        b = apply(inv, a)
        B = diagonal(b)
        check(sum(b) == 0, "centering after inversion")
        FB = trace(mul(C, B))
        source = m*eta*trace(mul(A, V, B))
        check(FB == source-m*trace(mul(h, C, B))-m*m*FB, "resolvent equation")
        raw1 = raw2 = tr1 = tr2 = Q()
        g1 = [G[i][i]-m for i in ids]
        g2 = [T[i][i]-w for i in ids]
        c = [C[i][i] for i in ids]
        for i, j in product(ids, repeat=2):
            if s[i][j] == 0:
                continue
            # Independently perform the two rank-one updates (-G Delta C-C Delta T).
            cuts = [(i, j)] + ([(j, i)] if i != j else [])
            val = sum(G[j][k]*C[l][i]+C[j][k]*T[l][i] for k, l in cuts)
            single = sum(G[j][k]*G[l][i] for k, l in cuts)
            base = G[j][j]*c[i]+c[j]*T[i][i]
            transpose = C[j][i]*(G[j][i]+T[j][i])
            active = (i != j and fault != "no transpose") or fault == "double diagonal"
            check(val == base+(transpose if active else 0), "real derivative")
            check(single == G[j][j]*G[i][i]+int(i != j)*G[j][i]*G[j][i],
                  "single derivative")
            raw1 += b[i]*s[i][j]*single
            raw2 += b[i]*s[i][j]*val
            if i != j:
                tr1 += b[i]*s[i][j]*G[j][i]*G[j][i]
                tr2 += b[i]*s[i][j]*transpose
            count += 1
        sg = apply(s, g1)
        sbg = apply(s, [b[i]*g2[i] for i in ids])
        # Move the linear terms of (20) and (22) to the left.
        lhs1 = sum((b[i]-m*m*x)*g1[i] for i, x in enumerate(apply(s, b)))
        residual1 = sum(b[i]*g1[i]*sg[i] for i in ids)+tr1
        check(m*raw1-m*m*trace(mul(B, G)) ==
              sum(b[i]*g1[i] for i in ids)-lhs1+m*residual1, "one-resolvent cancellation")
        residual2 = sum(c[i]*(b[i]*sg[i]+sbg[i]) for i in ids)+tr2
        check(m*raw2-m*m*FB == FB-FA+m*residual2, "two-resolvent cancellation")
        if (u, v) == (1, -1):
            # Verify the second cut via formal Taylor coefficients of both inverses.
            for i, j in [(0, 0), (0, 1), (1, 4)]:
                d = delta(n, i, j)
                gdot, tdot = one_cut(G, d), one_cut(T, d)
                g2c = scale(-1, mul(G, d, gdot))
                t2c = scale(-1, mul(T, d, tdot))
                c2 = scale(eta*eta, add(add(mul(g2c, A, T), mul(G, A, t2c)),
                                         mul(gdot, A, tdot)))
                target = add(mul(G, d, G, d, C), mul(C, d, T, d, T))
                if fault != "no mixed":
                    target = add(target, mul(G, d, C, d, T))
                check(c2 == target, "second cut")
                cdot = scale(eta*eta, add(mul(gdot, A, T), mul(G, A, tdot)))
                pdot = 2*sum((C[k][l].bar()*cdot[k][l]).a
                             for k, l in product(ids, repeat=2))
                udot = mat(n, lambda k, l: u*eta*gdot[k][l].b)
                wdot = mat(n, lambda k, l: v*eta*tdot[k][l].b)
                check(trace(add(mul(udot, A, W, A), mul(U, A, wdot, A))) == pdot,
                      "derivative of positive trace")
    check(signed_sum == P*(2 if fault == "wrong sign weight" else 1), "sign combination")
    return count



def check_words():
    # A word with two symmetric jumps starts at j=1 and ends at i=0.
    # A jump has ordered indices (0,1) or (1,0). Record the free entries.
    tally = [0, 0]
    for mid, left, right in product(range(3), range(2), range(2)):
        legs = [(1, left), (1-left, right), (1-right, 0)]
        off = [x != y for x, y in legs]
        if off[mid]:
            tally[0] += 1
        else:
            check(any(off[k] for k in range(3) if k != mid), "second-cut parity")
            tally[1] += 1
    # Differentiate eta^2 Tr(G A T A) as a circular word. A cut replaces
    # one resolvent by two resolvents separated by the direction d.
    words = ["gaga"]
    counts = []
    for order in range(1, 4):
        words = [s[:k]+"gdg"+s[k+1:] for s in words
                 for k, x in enumerate(s) if x == "g"]
        check(len(words) == factorial(order+1), "Leibniz multiplicity")
        for s in words:
            k = s.index("d")
            pieces = (s[k+1:]+s[:k]).split("d")
            lengths = sorted(p.count("a") for p in pieces if "a" in p)
            check(lengths in ([2], [1, 1]), "trace cuts")
            check(all(p == "g"+"ag"*p.count("a") for p in pieces), "chain ends")
            check(sum(p.count("g") for p in pieces if "a" in p) == 2+len(lengths),
                  "eta normalization")
        counts.append(len(words))
    return tally, counts


def check_skew(fault=""):
    # h=-1,2 with probabilities 2/3,1/3. Test (16) through degree 10
    # and both Taylor remainder envelopes with exact segment suprema.
    law = [(F(-1), F(2, 3)), (F(2), F(1, 3))]
    def moment(k):
        return sum(p*x**k for x, p in law)
    s, third = moment(2), moment(3)
    check(moment(0) == 1 and moment(1) == 0 and third != 0, "skew law")
    for k in range(11):
        v = s*k*moment(k-1) if k else 0
        c = third*comb(k, 2)*moment(k-2) if k >= 2 else 0
        if fault == "ignore skew":
            c = F(0)
        if k <= 2:
            check(moment(k+1) == v+c, "skew coefficient")
        for order in (2, 3):
            target = moment(k+1)-v-(c if order == 3 else 0)
            bound = F(0)
            if k >= order:
                for x, p in law:
                    y = abs(x)
                    w = (y**3/2+s*y if order == 2 else
                         y**4/6+s*y**2/2+abs(third)*y/2)
                    bound += p*w*factorial(order)*comb(k, order)*y**(k-order)
            check(abs(target) <= bound, "Taylor envelope")
    return s, third


def exponents(fault=""):
    # log_r K = k, log_r Lambda = x.  The domain is 0<=k<=1,
    # -(1+k)/2 <= x <= 1. Cut it at x=-k, x=0 and x=(1-3k)/2.
    # Compute all vertices by pairwise exact line intersections.
    lines = [(1, 0, 0), (1, 0, 1), (1, 2, -1), (0, 1, 1),
             (1, 1, 0), (0, 1, 0), (3, 2, 1)]
    points = set()
    for (a, b, c), (d, e, f) in product(lines, repeat=2):
        det = a*e-b*d
        if det:
            k, x = F(c*e-b*f, det), F(a*f-c*d, det)
            if 0 <= k <= 1 and -(1+k)/2 <= x <= 1:
                points.add((k, x))
    check(len(points) == 8, "polytope vertices")
    tests = 0
    for k, x in sorted(points):
        N, n, eta, M = F(5), F(2), F(-3), 5-k
        t = -(1+k)/2
        J = min(k, max(F(0), k+x))
        if fault == "no projection":
            J = k
        g = max(t-x, k-1)
        def le(lhs, rhs, label):
            nonlocal tests
            check(lhs <= rhs, label)
            tests += 1

        le(1, M+eta, "local input")
        le(-1, t, "floor")
        le(t, x, "bootstrap range")
        le(eta/2, x, "far endpoint")
        le(eta+1, 2*x, "far triple HS")
        le(eta+N/2+(eta+M)/2, 1+x, "far trace norm")
        le(eta+1+k/2, x, "far weighted double")
        le(k-N, J-n, "far row")
        le(eta+2*k, 0, "far weighted triple")
        if x <= 0:
            le(k+x, 1, "centered D compression")
            le(2*J+2-4*N-4*eta, 3*J-3*n, "near weighted triple")
        if x >= 0:
            le(3*k-3*N-3*eta, 3*J-3*n, "rough weighted triple")
        le(2*(k-n), -n, "averaged iteration")
        le(-M/2, -n, "averaged Taylor")
        le((J-n+3*J-3*n)/2, 2*(J-n), "averaged derivative")
        le(-M/2, g, "segment shift")
        le(2*eta+M, g+2*x, "source")
        le(J+x-1, g+2*x, "weighted transpose and trace")
        le(k-n+3*x, g+4*x, "variance derivative")
        le(1-M, k/2, "diagonal second cut")
        le(J/2, k/2, "off diagonal second cut")
        for q in range(3):
            cost = (k-M)/2 + (1+2*q)*x
            if fault == "crude skew" and q == 0:
                cost = n-M/2+x
            le(cost, g+(2+2*q)*x, "third moment")
        for q in range(4):
            le(n-M+(1+2*q)*x, g+(2+2*q)*x, "fourth remainder")
            power = 3 if fault == "wrong root" else 4
            le(g+(2+2*q)*x, (1+q)*(2*x+g/power), "moment root")
        le(k+t, (k-1)/2, "relative mass")
        le(t-M, -N, "row compression after closure")
        # Height descent: z is log_r(N*y), with 0 <= z <= 2.
        for z in (F(0), n):
            y = z-N
            le(-N/2-y/2, -z/2, "adjacent weighted column")
            le(-N+(N-y)/2, -z/2, "adjacent double product")
            le(-N/2-eta/2, -z/2, "distant weighted column")
            le(-N+1-eta, -z/2, "distant double product")
            le(-M/2, -z/2, "far tails in descent")
            le(-z, -z/2, "minor correction")
    return len(points), tests


def reject(label, checker, mutation, expected):
    try:
        checker(mutation)
    except Failure as err:
        check(str(err) == expected, "unexpected rejection reason")
        print("REJECT", label, "|", expected)
    else:
        raise Failure("negative control passed: "+label)


def main():
    print("PC-14874 | exact finite checks | rational and Gaussian rational arithmetic")
    print("PASS torus, inverses, Ward, positivity, both cancellations, derivatives |",
          matrix_checks(), "ordered signed contractions")
    tally, counts = check_words()
    print("PASS second-cut words | off-diagonal double =", tally[0],
          "| diagonal double with off-diagonal single =", tally[1])
    print("PASS circular trace cuts at orders 1, 2, 3 |", *counts)
    s, third = check_skew()
    print("PASS Taylor bounds through degree 10 | second moment =", s,
          "| third moment =", third)
    vertices, tests = exponents()
    print("PASS piecewise affine powers |", vertices, "vertices |", tests, "inequalities")
    controls = [
        ("omit real transpose", matrix_checks, "no transpose", "real derivative"),
        ("count diagonal twice", matrix_checks, "double diagonal", "real derivative"),
        ("drop mixed second cut", matrix_checks, "no mixed", "second cut"),
        ("double signed trace", matrix_checks, "wrong sign weight", "sign combination"),
        ("reverse minor correction", matrix_checks, "minor sign", "rank-one minor identity"),
        ("assume vanishing third moment", check_skew, "ignore skew", "skew coefficient"),
        ("retain crude row weight", exponents, "no projection", "weighted transpose and trace"),
        ("bound skew term entrywise", exponents, "crude skew", "third moment"),
        ("use excessive moment gain", exponents, "wrong root", "moment root"),
    ]
    for row in controls:
        reject(*row)
    print("PASS", len(controls), "negative controls failed as intended")
    print("Finite certificates only. The asymptotic argument requires proof review.")


if __name__ == "__main__":
    main()

