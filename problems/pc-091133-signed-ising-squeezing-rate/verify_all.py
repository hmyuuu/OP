#!/usr/bin/env python3
"""Arithmetic certificates and independent finite checks for proof.md.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Standard library, one thread. No floating-point calculations or network.
The dimension-independent arguments are in proof.md. This program checks
their algebra, constants, and exact finite realizations, not a formalization
of general linear algebra, real analysis or probability.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, factorial, prod
from collections import defaultdict

if not __debug__:
    raise SystemExit("Run without -O so that the certificates are checked.")

controls = []


def reject(name, false_claim):
    assert not false_claim, name
    controls.append(name)


def exp_bound(x, n=44):
    """Positive Taylor terms through n, then a geometric tail majorant."""
    x = Q(x)
    assert 0 <= x <= 3 and n >= 4
    term = total = Q(1)
    for j in range(1, n + 1):
        term *= x / j
        total += term
    return total, total + (term * x / (n+1)) / (1 - x/(n+2))


def lo(x):
    return exp_bound(x)[0]


def hi(x):
    return exp_bound(x)[1]


def decimal_bound(x, upward=False, digits=14):
    assert x >= 0
    n = 10**digits
    r = -((-x*n)//1) if upward else x*n//1
    return f"{r//n}.{r%n:0{digits}d}"


class Poly:
    """Sparse multivariate rational polynomials, monomials as sorted tuples."""
    def __init__(self, x):
        if isinstance(x, dict):
            self.c = {k: v for k, v in x.items() if v}
        elif isinstance(x, str):
            self.c = {(x,): Q(1)}
        else:
            assert isinstance(x, (int, Q))
            self.c = {(): Q(x)} if x else {}

    @staticmethod
    def lift(x):
        return x if isinstance(x, Poly) else Poly(x)

    def __neg__(self):
        return Poly({k: -v for k, v in self.c.items()})

    def __add__(self, x):
        z = defaultdict(Q, self.c)
        for k, v in self.lift(x).c.items():
            z[k] += v
        return Poly(z)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        z = defaultdict(Q)
        for k, a in self.c.items():
            for h, b in self.lift(x).c.items():
                z[tuple(sorted(k+h))] += a*b
        return Poly(z)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        return prod((self for _ in range(n)), start=Poly(1))

    def __truediv__(self, x):
        assert isinstance(x, (int, Q))
        return self * (Q(1)/x)

    def __eq__(self, x):
        return self.c == self.lift(x).c

    def derivative(self, name):
        return Poly({k[:k.index(name)] + k[k.index(name)+1:]: v*k.count(name)
                     for k, v in self.c.items() if name in k})

    def nonnegative_coeffs(self):
        assert all(v >= 0 for v in self.c.values()), self.c


def symbols(names):
    return tuple(Poly(x) for x in names.split())


def scalar_minimum():
    u, e = symbols("u e")
    def du(r):
        return r.derivative("u") + e*r.derivative("e")
    phi = e-u+u**3/6
    f = e*(2*u-1)-u**2+(u**4+2*u**3)/6
    assert u*du(e*phi)-e*phi == e*f
    assert du(f) == 1+(e-1)*(2*u+1)+(2*u**3+3*u**2)/3
    G = e-1-u-u**3/6
    assert du(du(G)) == e-u
    assert 1+G+u**3/3 == phi

    def f_bound(x):
        a, b = exp_bound(x)
        r = -x*x+(x**4+2*x**3)/6
        return tuple(sorted((a*(2*x-1)+r, b*(2*x-1)+r)))
    l, h = Q(0), Q(1)
    assert f_bound(l)[1] < 0 < f_bound(h)[0]
    for _ in range(58):
        x = (l+h)/2
        a, b = f_bound(x)
        if b < 0:
            l = x
        else:
            assert a > 0
            h = x
    assert f_bound(l)[1] < 0 < f_bound(h)[0]
    assert Q(".5693587021") < l < h < Q(".5693587022")
    a, b = lo(l), hi(h)
    assert a > h
    c0, c1 = a*(a-h+l**3/6)/h, b*(b-l+h**3/6)/l
    assert Q("3.8130396854") < c0 < c1 < Q("3.8130396855")
    print("PASS scalar derivative, convexity and Taylor tail certificates")
    print("     u_* in ["+decimal_bound(l)+", "+decimal_bound(h, True)+"]")
    print("     C_1 in ["+decimal_bound(c0)+", "+decimal_bound(c1, True)+"]")
    reject("put u_* below 0.56", l <= Q(".56"))
    reject("put C_1 above 3.82", c1 >= Q("3.82"))
    return l, c1


def algebra():
    # Polynomial identities after clearing positive denominators.
    v,c,z,x,y,s,w,k,a,t,r,h,u,M,R,d,m,b,L,J = symbols(
        "v c z x y s w k a t r h u M R d m b L J")
    assert (v+c**2-z)*(1-z)-c**2 == z**2-(v+c**2+1)*z+v
    assert 1-(1+r)*(1-r) == r**2            # log(1+r) lower bound, derivative
    assert (1-r**2/2)**2-(1-r**2) == r**4/4
    assert r**2/4+w**2-r*w == (r/2-w)**2
    assert r**2/4+1-r == (r/2-1)**2
    assert (R-2*y*x+y**2) == (R-x**2)+(x-y)**2
    assert R-2*y*y+y**2 == R-y**2
    # k! B^2 >= 2 M y^k B - M^2 y^(2k)/k! with a=k!, z=M y^k.
    assert a*(a*b**2-2*z*b)+z**2 == (a*b-z)**2
    # Cubes, contractions and marked repeats, symbolically for three slots.
    assert x**3-y**3 == (x-y)*(x**2+x*y+y**2)
    assert (x+y+z)**3-3*(x+y+z)*(x**2+y**2+z**2)+2*(x**3+y**3+z**3) == 6*x*y*z
    assert x*y*(c+z-x-y) == c*x*y+z*x*y-x**2*y-x*y**2
    assert r**2-y*z == r*(r-y)+y*(r-z)
    # Identity (15) after using Pi l=l, l.g=0. k=j, n=j intersection.
    assert R+x+y-2*r*(r+z)+r**2*w-(s+y-r**2*w) == R-s+x-2*r*(r*(1-w)+z)
    assert 3*k*(1-k)-(1-k**2) == (1-k)*(2*k-1)
    assert 1-(1-h)**2 == h*(1+1-h)
    assert 2*(x**2+y**2)-(x+y)**2 == (x-y)**2
    # Test slopes a=A/Q and t=T/q. Cleared forms of the two maxima.
    assert (a*x-z)**2 == a*a*x*x-2*a*x*z+z*z
    # (7a), (15a): quadratic remainder, distance comparison, and
    # exact completion of the square after multiplying by 64 alpha^2.
    assert (r*r-y*y)**2 == (r-y)**2*(r+y)**2
    assert (r+y)**2-(r*r-2*y*z+y*y) == 2*y*(r+z)
    assert Q(5,4)*(r+w)/2-w == (5*r-3*w)/8
    assert 64*a*a*(a*a*x*x/4-5*x/8)+25 == (4*a*a*x-5)**2
    assert (1+x)**2-x**2 == 1+2*x
    # (1-r) is used with r=p_j/M in estimating the diagonal.
    assert (r+(1-r))*z == z
    assert (M**4*y**3)**2 == M**2*y**6*(M**2)**3
    assert (M**2*y**3)**2 == M**2*y**6*M**2
    assert t**2*L**2-2*t*J*L+J**2 == (t*L-J)**2
    assert Q(".16")*s*s+Q("6.25")*J*J-2*s*J == (Q(".4")*s-Q("2.5")*J)**2
    assert 4*a*(a*x*x-b*x*y)+b*b*y*y == (2*a*x-b*y)**2
    for p in (1,3):
        (1-(1-p*s)*(1+s)**p).nonnegative_coeffs()
    assert 1-u*(2-u) == (u-1)**2
    assert 2-u/2+u**2/3-Q(29,16) == (u-Q(3,4))**2/3
    # For kappa in [3/4,1], 1+kappa <= 4 kappa^2.
    K = Q(3,4)+x
    (4*K**2-1-K).nonnegative_coeffs()
    # Common-neighbor linear term and the cancellation of c^2.
    assert 1+z*d*(d-1)*w-z*d**2*w == 1-z*d*w
    # Kernel of Cauchy-Schwarz, applicable to any finite sum.
    assert (x*x+y*y)*(z*z+w*w)-(x*z+y*w)**2 == (x*w-y*z)**2
    # Repeat count after clearing k!/(k-2)!.
    assert k*(k-1)/2 == (k**2-k)/2
    # Without replacement: B=K+x, K=r+y+2, x,y>=0. For a specified
    # first and second new pair, conditional selection probabilities
    # are each <= K/B. Cross-multiply before checking coefficients.
    K = r+y+2
    B = K+x
    for j in (0,1):
        (K*(B-r-j)-B*(K-r-j)).nonnegative_coeffs()
    # Determinant comparison and the conversion from v to scaled xi^2.
    assert (1+v+c**2)*z-v == z**2-((1-z)*(v+c**2-z)-c**2)
    assert M**2*(M*y)**2 == M**4*y**2
    # Substitution of w = M y into the two tests.
    assert M*(M*y)**3 == M**4*y**3
    assert M*y*(M*y**2+t) == M**2*y**3+M*y*t
    # Normalized sum of q, nontriple part and two triple terms.
    assert (1+s)+(z-1-u-u**3/6)+(2-4*s)*u**3/6 == z-u+u**3/6+s*(1-2*u**3/3)
    # Check the Taylor remainder coefficient in (7a) and the two
    # scalar changes of variable used for the stability estimate.
    assert (a*R/2-a*u/2)**2 == a*a*(R-u)**2/4
    assert (y*y-r*r)**2 == (y-r)**2*(y+r)**2
    assert (m*m)*y**2-2*m*y*x+x**2 == (m*y-x)**2
    # The substitutions used in (10)-(12) and the normalization of both tests.
    N, D = m**3, m**2
    assert N**2 == D**3 and D*m == N
    assert N*m == D**2                     # N/m^4 = 1/m
    assert N*m == m**2*D                    # N/(m^2 d)=1/m
    assert (N*m)**2 == N*(N*D)              # diagonal Cauchy normalization
    assert (N*z)**3 == N**3*z**3            # first test norm
    # Each term of the Gram trace identity contracts the same four
    # factors under a different ordering (two sites and two columns).
    assert (x*y)*(z*w) == (x*z)*(y*w)
    print("PASS symbolic identities for (3)-(19) and positive-square certificates")


def lower_constants(u_min, c_max):
    b = 300000
    m = b**2
    d = m*m
    alpha, A, C = Q(".99"), Q(".498"), Q(".499")
    assert Q(10**12,m)>11 and 2100*(11-c_max)>1
    # All size-dependent errors below are maximal at m=b^2.
    assert 4*(1+d) <= 5*(d-4) and Q(1,4)-Q(6,d) >= C*C
    assert 1-Q(b*b,2*d) >= alpha and b <= m
    # Maxima of r^nu exp(-gamma*r) at nu/gamma.
    assert 2 <= alpha*lo(1) and 1 <= Q(4,9)*alpha*lo(1)
    assert 2 <= lo(1) and 27 <= 4*lo(3)
    assert hi(Q(5,4)) < 4 and 2*4*4 <= 32
    assert 1/(2*(alpha/2-Q(1,4))) <= 10
    # sigma exp(-sigma/4) <= 4(1-exp(-sigma/2)) follows by
    # 1-exp(-x) >= x exp(-x) at x=sigma/4.
    assert Q(b*b,d) <= 3  # sin >= b/(2m) for |tan| >= b/m
    assert C-Q(32,b) >= A and 2/alpha <= 3
    assert 2 < A*lo(2*alpha) and 4*alpha > 1
    assert Q(32,b)+Q(10,d) <= Q(".001")*A**2/2
    assert Q(".999")**2 >= Q(".998")
    assert Q(64,b)+Q(6,d) <= Q(".001")*A**2
    assert 1-Q(2*b*b,d) >= Q(".999")
    assert Q(".999")*lo(1)*(1+Q(".998")/2) > 4*Q("1.001")
    # (10), (11), (12). Rational majorants for all square roots.
    assert Q("5.5")**2 >= 30 and Q("2.25")**2 >= 5
    assert Q("5.5")+Q("2.25")+2+1 <= 24*C
    assert 1/A <= 3 and 10+1/A <= 13
    assert Q(5,4)*Q(".9")**2 >= 1 and 10 <= b
    assert 200*(3+1)+(Q(5,4)*3+2)/A**2 <= 900
    assert 2*3**2*24**2 <= 11000 and 2*24*13*30 <= 20000
    assert 3*32 <= 100 and 3*Q("2.25")+Q(6,m) <= 10
    # (13)-(16), including the coefficient of the norm of the diagonal.
    assert 2 <= Q(3,2)**2 and 8*hi(Q(1,2)) < 16
    assert 4*2*4 <= 32 and 32+4+32+4+16+2 == 90
    assert (5-3*A)/8+25/(64*alpha**2) < alpha
    assert 3*Q(2,3) <= 2 and Q("2.25")*3/2+4 < 8
    assert 1/A**2 <= 5 and 5+Q("6.25") <= 12
    assert 2*5*1 <= 10 and 4+Q(3,2)*Q("2.25") <= 8
    assert 12*11000+(12*20000)**2/(4*Q(".08")) < 2*10**11
    assert 10*Q(100,b)+2*(2+Q(90,b))+Q(".08") <= Q("4.09")
    assert Q(".16")+Q(".08") <= Q(".24")
    assert 10*10+2*8+10+2*10**11 < 21*10**10
    # Uniform scalar closing step. Also covers cases outside the sublevel.
    assert A**2/3-Q(".24")/6 > Q(".04")
    assert Q("4.09")/6+Q(64,b) < Q(".69")
    assert Q(21*10**10,6)+Q(20,m) < 4*10**10
    assert A*lo(alpha/2) > Q(".8")
    assert hi(1)/2 <= 2 and hi(1)+Q(1,6) < 4
    assert A*A*Q(29,16) > Q(".44")
    assert Q(".44")*Q("1.8")-Q(".69")-4*Q(64,b) > Q(".03")
    assert 4*10**10+8+Q(24,m) < 5*10**10
    assert A**4 > Q(".06") and 5*10**10/A**4 < 10**12
    assert u_min > Q(1,4) and 8*3/A+8 <= 60
    assert 60/Q(".03")+16*2 <= 2100 and 2100*(4-c_max) >= 1
    print("PASS uniform rational bounds (5)-(17), lower bound and stability for all m >= 2")


def upper_constants(u_min, c_max):
    # Clear denominators and put m=1000+x. A polynomial with nonnegative
    # coefficients in x is nonnegative on the whole half-line.
    x = Poly("x")
    m = 1000+x
    N, d = m**3, m**2
    D = d-1
    checks = [
        (m+1)*(N-2)**2 - N*d**2,
        (m+70)*D**3 - m*N*(m+20)**3,
        2*D**5 - m**2*N*(m+40)**5,
        3*D - 2*m*(m+7),
        (d+2)*D-d**2,
    ]
    for p in checks:
        p.nonnegative_coeffs()
    assert 3+4*2*2 <= 20 and 3+4*2*4 <= 40 and 3+4 <= 7
    assert hi(1)-1 < 2 and hi(1)-sum(Q(1,factorial(k)) for k in range(5)) < 1
    assert Q(70,6)+Q(2,1000)+3 < 30
    assert (1+Q(2,1000**2))*30*hi(1)/u_min+2*c_max/1000 < 1000
    print("PASS all-size moment and upper-bound certificates (18)-(19) for m >= 1000")


def zero(n):
    return [[Q(0) for _ in range(n)] for _ in range(n)]


def dot(x, y):
    assert len(x) == len(y)
    return sum((a*b for a, b in zip(x, y)), Q(0))


def norm2(x):
    return dot(x, x)


def apply(A, x):
    return [dot(r, x) for r in A]


def frob2(A):
    return sum(map(norm2, A))


def cross(X, p, Y):
    n = len(p)
    return [[sum(p[i]*X[i][j]*Y[i][k] for i in range(n))
             for k in range(n)] for j in range(n)]


def projector(rows, n):
    # Rational Gram-Schmidt. Preserve exact dependencies, including zero rows.
    basis = []
    A = zero(n)
    for r in rows:
        v = list(r)
        for w in basis:
            a = dot(w, v)/norm2(w)
            v = [x-a*y for x, y in zip(v, w)]
        if norm2(v):
            basis.append(v)
            d = norm2(v)
            for j, k in product(range(n), repeat=2):
                A[j][k] += v[j]*v[k]/d
    assert sum(A[i][i] for i in range(n)) == frob2(A) == len(basis)
    assert all(apply(A, r) == r for r in rows)
    assert all(apply(A, r) == r for r in A)
    return A


def subsets(row):
    support = tuple(i for i, x in enumerate(row) if x)
    for k in range(len(support)+1):
        yield from combinations(support, k)


def parameters(n, edges):
    # Rational half-angle tangents. Both signs and near-endpoints are exact.
    T, cosine = zero(n), [[Q(1)]*n for _ in range(n)]
    for (i,j), r in edges.items():
        assert i < j and 0 < abs(r) < 1 and isinstance(r, Q)
        T[i][j] = T[j][i] = 2*r/(1-r*r)
        cosine[i][j] = cosine[j][i] = (1-r*r)/(1+r*r)
        assert cosine[i][j]**2*(1+T[i][j]**2) == 1
    p = [prod(r, start=Q(1)) for r in cosine]
    return T, cosine, p


def labels(T, p):
    n = len(T)
    d = max(sum(bool(z) for z in r) for r in T)
    amps = [defaultdict(Q) for _ in range(d+1)]
    diag3 = Q(0)
    for i, row in enumerate(T):
        check = Q(0)
        for S in subsets(row):
            k = len(S)
            a = p[i]*prod(row[j] for j in S)
            check += a*a
            if k == 3:
                diag3 += a*a
            label = sum(1 << j for j in S)
            if k % 2 == 0:
                label |= 1 << i
            amps[k][label] += a
        assert check == 1
    V = [sum((a*a for a in bucket.values()), Q(0))/n for bucket in amps]
    for k, bucket in enumerate(amps):
        assert len(bucket) <= n*comb(d,k)
        assert sum(bucket.values())**2 <= V[k]*n*n*comb(d,k)
        assert factorial(k)*comb(d,k) <= d**k
    c = sum(amps[1].values(), Q(0))/n if d else Q(0)
    V += [Q(0)]*max(0,4-len(V))
    q, M = norm2(p)/n, sum(p)/n
    s = apply(T,p)
    assert sum(s)/n == c and V[0] == q and V[1] == norm2(s)/n
    v = sum(V)-c*c
    assert v == q+sum((x-c)**2 for x in s)/n+sum(V[2:]) and v >= M*M
    return (M,c,sum(V)), V, diag3/n


def cmul(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def direct(n, edges):
    # Computational basis, no use of the label formula. Each edge phase
    # (den - i*num*z_i*z_j) is missing only a common normalization.
    signs = [[1-2*((k >> j)&1) for j in range(n)] for k in range(1 << n)]
    psi = []
    for Z in signs:
        amp = (1,0)
        for (i,j), x in edges.items():
            amp = cmul(amp, (x.denominator, -x.numerator*Z[i]*Z[j]))
        psi.append(amp)
    den = sum(a*a+b*b for a,b in psi)
    assert den == (1 << n)*prod(x.denominator**2+x.numerator**2 for x in edges.values())
    X = Y = Zm = YY = ZZ = YZ = 0
    for k, Z in enumerate(signs):
        a,b = psi[k]
        xr = xi = yr = yi = 0
        for j,z in enumerate(Z):
            r,s = psi[k ^ (1 << j)]
            xr += r
            xi += s
            yr += z*s
            yi -= z*r
        X += a*xr+b*xi
        Y += a*yr+b*yi
        Zm += sum(Z)*(a*a+b*b)
        YY += yr*yr+yi*yi
        ZZ += sum(Z)**2*(a*a+b*b)
        YZ += sum(Z)*(a*yr+b*yi)
    assert Y == Zm == 0 and ZZ == n*den
    return Q(X,n*den), Q(YZ,n*den), Q(YY,n*den)


def check_rows(T, cosine, p, m, cutoff):
    """Independent coefficient and marked-pair checks, including the tail."""
    n = len(T)
    d = m*m
    assert cutoff <= 1
    for i, row in enumerate(T):
        assert sum(bool(x) for x in row) <= d
        small = [x if abs(x) <= cutoff else Q(0) for x in row]
        R = norm2(small)
        x = sum(small)/m
        assert x*x <= R
        kap = prod((cosine[i][j] for j in range(n) if abs(row[j])>cutoff), start=Q(1))
        sig = sum(1-c**2 for c in cosine[i])
        sigg = sum(1-cosine[i][j]**2 for j in range(n) if abs(row[j])>cutoff)
        assert p[i]*sig <= 1 and p[i]**2*sig**3 <= 4
        assert kap*sigg <= 2*(1-kap)
        assert all((p[j]*row[j])**2 <= 1-cosine[i][j]**2 for j in range(n))
        deleted = Q(0)
        for S in subsets(row):
            if any(abs(row[j])>cutoff for j in S):
                deleted += p[i]*prod(abs(row[j])/m for j in S)
        assert deleted*cutoff*m <= 32*(1-kap)
        coef = [Q(1)]
        for v in small:
            if v:
                coef = [a+b*v/m for a,b in zip(coef+[Q(0)], [Q(0)]+coef)]
        r = sum(map(abs,small))/m
        assert r <= 3
        assert coef[0] == 1 and (coef[1] if len(coef)>1 else Q(0)) == x
        # Terms through degree n, with the full certified tail beyond it.
        err = Q(0)
        for k in range(2,n+1):
            ek = coef[k] if k<len(coef) else Q(0)
            diff = abs(ek-x**k/factorial(k))
            assert diff <= comb(k,2)*R/d*r**(k-2)/factorial(k)
            err += diff
        tail = hi(abs(x))-sum(abs(x)**k/factorial(k) for k in range(n+1))
        assert p[i]*(err+tail) <= Q(10,d)


def check_tensors(T, cosine, p, V, cutoff):
    """Exact rational contractions, projectors and the omitted diagonal."""
    n = len(T)
    I = range(n)
    M = sum(p)/n
    Z = [[r[j]*p[j] for j in I] for r in T]
    l = [[x if abs(x)<=cutoff else Q(0) for x in r] for r in T]
    g = [[x-y for x,y in zip(r,s)] for r,s in zip(T,l)]
    l2 = [[x*x for x in r] for r in l]
    W = cross(Z,p,Z)
    # Exercise the second split at an independent exact threshold here.
    # The all-size constants for the actual 10/m threshold are above.
    U = [[x*x if abs(x) <= Q(2,5) else Q(0) for x in row] for row in l]
    D = cross(Z,p,U)
    P = [projector([l[i] for i in I if l[i][j]],n) for j in I]
    s = list(map(sum,Z))
    c = sum(s)/n
    assert all(W[j][j] <= 1 for j in I)
    # The X^T Y inequality via its exact Gram identity and Cauchy-Schwarz.
    scale = Q(2,5)/M
    E = [[U[i][k]-scale*Z[i][k] for k in I] for i in I]
    R = cross(Z,p,E)
    assert all(D[j][k] == scale*W[j][k]+R[j][k] for j,k in product(I, repeat=2))
    assert frob2(R) == sum(p[i]*p[j]*dot(Z[i],Z[j])*dot(E[i],E[j])
                            for i,j in product(I, repeat=2))
    assert frob2(R)**2 <= frob2(W)*frob2(cross(E,p,E))
    assert frob2(D) <= 2*scale**2*frob2(W)+2*frob2(R)
    acc = zero(n)
    aa = bb = cc = ab = ac = bc = Q(0)
    raw = Q(0)
    for j,k,h in product(I,repeat=3):
        x = sum(p[i]*T[i][j]*T[i][k]*T[i][h] for i in I)
        raw += x*x
        if j==k or j==h or k==h:
            x = Q(0)
        y = p[j]*p[k]*p[h]
        z = p[j]*P[j][k][h] if k!=h else Q(0)
        acc[j][k] += x*y
        aa += x*x
        bb += y*y
        cc += z*z
        ab += x*y
        ac += x*z
        bc += y*z
    for j,k in product(I,repeat=2):
        if j!=k:
            assert acc[j][k] == c*W[j][k]+sum(
                p[i]*Z[i][j]*Z[i][k]*(s[i]-c-Z[i][j]-Z[i][k]) for i in I)
        else:
            assert not acc[j][k]
    assert aa == 6*n*V[3] and bb == norm2(p)**3
    assert cc == sum(p[j]**2*(frob2(P[j])-sum(P[j][k][k]**2 for k in I)) for j in I)
    assert abs(bc) <= n*n
    assert ab == sum(p[i]*(s[i]**3-3*s[i]*norm2(Z[i])+2*sum(z**3 for z in Z[i])) for i in I)
    test = Q(0)
    diag = tail = Q(0)
    for i,j in product(I,repeat=2):
        A = P[j]
        def off(row):
            return sum(row[k]*row[h]*A[k][h] for k,h in product(I,repeat=2) if k!=h)
        v = T[i].copy()
        v[j] = Q(0)
        omega = off(v)
        test += p[i]*Z[i][j]*omega
        diag += p[i]*Z[i][j]*sum(U[i][k]*A[k][k] for k in I)
        tail += p[i]*Z[i][j]*sum((l2[i][k]-U[i][k])*A[k][k] for k in I)
        for row in (v,g[i]):
            kap = prod((cosine[i][k] for k in I if row[k]), start=Q(1))
            e2 = sum((row[k]*row[h])**2 for k,h in combinations(I,2))
            assert off(row)**2 <= 2*e2 and kap*abs(off(row)) <= 3*(1-kap)
            assert kap**2*prod(1+x*x for x in row) == 1
        if l[i][j]:
            assert dot(l[i],apply(A,g[i])) == 0
            assert omega == (norm2(l[i])-sum(l2[i][k]*A[k][k] for k in I)+off(g[i])
                             -2*l[i][j]*(l[i][j]*(1-A[j][j])+dot(A[j],g[i])))
    assert ac == test and diag == sum(D[j][k]*P[j][k][k] for j,k in product(I,repeat=2))
    assert diag**2 <= frob2(D)*sum(P[j][k][k]**2 for j,k in product(I,repeat=2))
    bt = [sum(l2[i])-sum(U[i]) for i in I]
    assert tail <= sum(p[i]*bt[i]*(s[i]+sum(map(abs,Z[i])))/2 for i in I)
    diag_a = sum(D[j][k]*P[j][k][k]*p[j]/M for j,k in product(I,repeat=2))
    assert diag_a**2 <= frob2(D)*sum((p[j]*P[j][k][k]/M)**2 for j,k in product(I,repeat=2))
    assert (diag-diag_a)**2 <= frob2(D)*sum((1-p[j]/M)**2*frob2(P[j]) for j in I)
    # Nontrivial rational slopes of the two test tensors.
    a,t = Q(3,7), Q(5,11)
    assert aa >= 2*a*ab+2*t*ac-a*a*bb-t*t*cc-2*a*t*bc
    return raw, aa, cc


def spin_checks():
    I = list(combinations(range(4),2))
    for signs in product((-1,1), repeat=6):
        edges = {ij: Q(sign,3) for ij,sign in zip(I,signs)}
        T,cosine,p = parameters(4,edges)
        data,V,_ = labels(T,p)
        assert direct(4,edges) == data
    # m=2, including three isolated spins. One tangent reversed.
    plain = {(i,j):Q(1,3) for i in range(2) for j in range(2,5)}
    signed = dict(plain)
    signed[0,2] *= -1
    cases = [
        {}, plain, signed,
        {(i,(i+1)):Q((-1)**i,i+3) for i in range(7)},
        {(0,1):Q(10**12-1,10**12), (1,2):Q(1-10**10,10**10),
         (0,2):Q(-1,7),(0,3):Q(1,6),(1,3):Q(2,7),(2,3):Q(-1,4),
         (0,4):Q(1,9),(3,7):Q(-1,11),(5,7):Q(4,13),(4,6):Q(-2,5)},
        {(i,j):Q((-1)**(i*j+i+1),i+j+2) for i in range(4) for j in range(4,8)},
    ]
    outcomes = []
    for edges in cases:
        T,cosine,p = parameters(8,edges)
        lhs,V,d3 = labels(T,p)
        assert direct(8,edges) == lhs
        assert direct(8,{ij:-v for ij,v in edges.items()}) == (lhs[0],-lhs[1],lhs[2])
        for cutoff in [Q(1,2),Q(1)]:
            check_rows(T,cosine,p,2,cutoff)
            raw,aa,cc = check_tensors(T,cosine,p,V,cutoff)
        outcomes.append((lhs,V[3],d3,raw,aa,cc))
    pos,neg = outcomes[1:3]
    assert pos[1] == 2*pos[2] > 0 and neg[1] == 0 and neg[2] == pos[2]
    assert neg[3] > neg[4] == 0 and neg[5] > 0 and neg[0][1] > 0
    reject("signed triple norm dominates its positive diagonal",neg[1] >= neg[2])
    reject("absolute tangents preserve V3",pos[1] == neg[1])
    reject("include repeated leaves in 6 N V3",neg[3] == neg[4])
    reject("mistaken covariance sign",direct(8,signed)[1] == -neg[0][1])
    print("PASS independent computational-basis vs label covariance (64 sign patterns, 6 eight-spin cases and reversals)")
    print("PASS rational row, contraction, rank, diagonal and projector tests, including near-endpoint tangents")
    print(f"     signed K_{{2,3}}: V3={neg[1]}, diagonal={neg[2]}, unrestricted tensor norm squared={neg[3]}")


def integer_label_yy(neighbors, D):
    """Tangent 3/4, common amplitude denominator 5^D. All labels, all orders."""
    n = len(neighbors)
    yy = 0
    for k in range(D+1):
        total = defaultdict(int)
        amp = 3**k*4**(D-k)
        for i,row in enumerate(neighbors):
            own = (1 << i) if k % 2 == 0 else 0
            for S in combinations(row,k):
                total[own+sum(1 << j for j in S)] += amp
        yy += sum(t*t for t in total.values())
    return Q(yy,n*25**D)


def finite_control():
    # Uniform half-angle tangent 1/6 on the 8-cycle with jumps 1 and 2.
    edges = {(i,j): Q(1,6) for i,j in combinations(range(8),2)
             if j-i in (1,2,6,7)}
    T, cosine, p = parameters(8,edges)
    assert set(t for r in T for t in r if t)=={Q(12,35)}
    assert len(edges)==16 and all(sum(bool(t) for t in r)==4 for r in T)
    M,c,V = direct(8,edges)
    assert labels(T,p)[0] == (M,c,V)
    w = Q(12,35)**2
    assert M==Q(35,37)**4 and c==4*M*Q(12,35)
    assert V==1+M*M*(12*w+6*w*w)
    z=M*M/2
    det=(V-z)*(1-z)-c*c
    assert det == Q(-4618284523873840054734911,49350047656868665449096964)
    assert det < 0 and 4*z==2*M*M and 2<Q("3.8130396854")
    reject("m^2 xi^2 >= C_1 at every finite size (would require det >= 0)",det>=0)
    print(f"PASS eight-spin circulant with t=12/35: det(B - M^2 I/2)={det} < 0")


def graph_checks():
    rejected = False
    for m in (2,3):
        n,d = m**3,m*m
        D = d-d%2
        B = (n-1)//2
        K = D//2
        pairs = range(1,B+1)
        def label(z):
            z %= n
            return min(z,n-z) if z and 2*z!=n else 0
        rho = Q(K,B)
        # The all-size bound n*rho^2 <= m+1 above uses m >= 1000.
        # At m=2 it fails, so use the exact empty-conditioning
        # probability of two distinct selected pairs in these tiny cases.
        assert 2 <= K <= B
        assert n*Q(K*(K-1), B*(B-1)) <= m+1
        # Direct check of the term-dependency counts, including even n.
        for x in range(1,n):
            terms = [(label(z),label(z-x)) for z in range(n)]
            assert sum(a==b and a!=0 for a,b in terms) <= 2
            assert all(sum(j in ab for ab in terms) <= 4 for j in pairs)
        for r in range(K+1):
            if B-r>=2:
                assert Q((K-r)*(K-r-1),(B-r)*(B-r-1)) <= rho**2
        total = comb(B,K)
        counts = [[0,0,0,0] for _ in range(n)]
        forced = defaultdict(int)
        P0 = Q(16,25)**D
        w = Q(9,16)
        odd = [(Q(25,16)**h-Q(7,16)**h)/2 for h in range(D+1)]
        for h in range(D+1):
            assert odd[h] == sum(comb(h,k)*w**k for k in range(1,h+1,2))
        for chosen in combinations(pairs,K):
            S = {s for j in chosen for s in (j,n-j)}
            assert len(S)==D and not 0 in S
            neighbors = [tuple(sorted((i+s)%n for s in S)) for i in range(n)]
            assert all(i in neighbors[j] for i in range(n) for j in neighbors[i])
            h = [len(S.intersection(row)) for row in neighbors]
            assert h[0]==D and sum(h[1:])==D*(D-1)
            for x in range(1,n):
                a = int(x in S)
                assert h[x] == sum(z in S and (z-x)%n in S for z in range(n))
                counts[x][0] += h[x]**3
                counts[x][1] += h[x]**5
                counts[x][2] += a*h[x]
                counts[x][3] += a
            for r in range(K+1):
                for given in combinations(chosen,r):
                    for x in range(1,n):
                        forced[given,x] += h[x]
            # All circulants, compare the overlap formula to a fresh label norm.
            yy = integer_label_yy(neighbors,D)
            no_adj = 1+P0*sum(odd[v] for v in h[1:])
            correction = w*sum(odd[h[x]] for x in S)
            assert yy == no_adj+P0*correction
            v = 1-P0*D*w+P0*(sum(odd[j]-w*j for j in h[1:])+correction)
            assert yy-P0*D**2*w == v
            if n==8:
                edges = {(i,j):Q(1,3) for i in range(n) for j in neighbors[i] if i<j}
                M,c,V = direct(n,edges)
                assert V==yy and M*M==P0 and c==M*D*Q(3,4)
                if correction and not rejected:
                    reject("omit the imaginary adjacency contribution",V==no_adj)
                    rejected = True
        assert len(forced) == (n-1)*sum(comb(B,r) for r in range(K+1))
        for (given,x),value in forced.items():
            r = len(given)
            assert value <= comb(B-r,K-r)*(m+3+4*r)
        for cube,fifth,ah,a in counts[1:]:
            assert cube <= total*(m+20)**3 and fifth <= total*(m+40)**5
            assert ah <= a*(m+7)
        print(f"PASS m={m}: all {total} fixed-degree circulants, {len(forced)} conditional means, moments and exact variance")
    assert rejected


def main():
    minimum = scalar_minimum()
    algebra()
    lower_constants(*minimum)
    upper_constants(*minimum)
    spin_checks()
    graph_checks()
    finite_control()
    assert len(controls)==len(set(controls))==8
    for label in controls:
        print("REJECTED",label)
    print("PASS all certificates, finite identities and 8 negative controls")
    print("Scope: exact arithmetic and algebraic checks. See proof.md for dimension-independent deductions.")


if __name__ == "__main__":
    main()
