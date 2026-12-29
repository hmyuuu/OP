#!/usr/bin/env python3
"""PC-14806. Exact checks, no third-party libraries, no file or network I/O."""
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import comb, isqrt, prod
from functools import lru_cache
import sys


class Rejection(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Rejection(message)


def negative(label, action, reason):
    try:
        action()
    except Rejection as exc:
        require(str(exc) == reason, "unintended negative-control failure")
        print("REJECTED", label, "-", exc)
    else:
        raise Rejection("bad certificate accepted: " + label)


# A Laurent polynomial in M. Check positivity on the full real ray by
# clearing negative powers, then expanding in nonnegative powers of M-128.
class Poly:
    def __init__(self, coeff):
        if not isinstance(coeff, dict):
            coeff = {0: coeff}
        self.c = {i: F(a) for i, a in coeff.items() if a}

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        d = self.c.copy()
        for i, a in other.c.items():
            d[i] = d.get(i, 0) + a
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({i: -a for i, a in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        d = {}
        for i, a in self.c.items():
            for j, b in other.c.items():
                d[i+j] = d.get(i+j, 0) + a*b
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(n >= 0, "power")
        p = Poly(1)
        for _ in range(n):
            p = p*self
        return p

    def positive(self, name):
        shift = -min(0, min(self.c, default=0))
        d = {i+shift: a for i, a in self.c.items()}
        for k in range(max(d, default=0)+1):
            b = sum(a*comb(i, k)*128**(i-k) for i, a in d.items() if i >= k)
            require(b > 0 if k == 0 else b >= 0, name)


def envelopes():
    M, x = Poly({1: 1}), Poly({-1: 1})
    t, eta, invN = x**16, x**4, 64*x
    # 16 ln M <= M-1 at 128 using ln 2 < 1 and positive derivative of slack.
    require(16*7 < 127, "base log estimate")
    a = x**3
    e = {
        "log derivative": M-16,
        "series tail": x-17*M*x**4,
        "root upper bound": x**12-6*M*t,
        "root lower bound": 6*t*(1-x)-t*t,
        "rounding budget": F(1,8)*invN-x-F(1,3)*x**6-2*M*x**12,
        "z >= 1/2": 1-3*x**12,
        "positive Gram": 1-2*(t+3*t**3),
        "vacuum gap": 1-t-M*t,
        "higher sector weight": 1-4*M*t,
        "upper inverse likelihood": (1-x**5)*(1+eta)-1,
        "lower inverse likelihood": eta-x**5,
        "singleton loss": F(3,8)*invN-2*t-(a+M*t)*(M+1)-a,
        "degree two": a*M**10-12*(2*M)**2,
        "degree induction": M**5-2*M,
        "Bob loss": F(1,16)*invN-M*(eta+2*t**6),
        "s below 2t": 1-3*t*t,
        "small Ns": 1-4*M*t,
        "log correction": eta-4*M*t,
        "Eve prefactor": (1+a)*(1-eta)*(1-4*M*t)-(1+3*t*t),
        "Eve loss": F(1,16)*invN-a*M-(1+a)*eta,
        "limit input distance": 4*x**6-(2*x**12+2*t+2*x**6),
    }
    for name, slack in e.items():
        slack.positive(name)
    print("PASS", len(e), "polynomial slacks on M >= 128, including all higher degrees")


def series(b, m):
    require(1 <= b <= 2, "log reduction")
    w = (b-1)/(b+1)
    return sum((2*w**(2*j+1)/(2*j+1) for j in range(m)), F(0))


def parameters(n):
    require(n >= 2, "N >= 2")
    M = 64*n
    t = F(1, M**16)
    J = 1/(n*t)
    require(J.denominator == 1, "J integer")
    k = J.numerator.bit_length()-1
    m = 2*(M-1).bit_length()+10
    ell = k*series(F(2), m)+series(J/2**k, m)
    r2 = 6*(ell+F(1, 2*n))/t
    j = isqrt(r2.numerator//r2.denominator)
    require(j*j <= r2 < (j+1)**2, "integer floor")
    return j*t, t, ell


# Independent dyadic interval logs. Bound the reduced atanh series on a
# 2^-P grid by directed integer rounding. All returned endpoints are exact.
P = 640
G = 1 << P


def ceil_div(a, b):
    return -((-a)//b)


@lru_cache(maxsize=4096)
def log_small(b):
    require(1 <= b <= 2, "log interval domain")
    w = (b-1)/(b+1)
    a, d = w.numerator*G, w.denominator
    low, high = a//d, ceil_div(a, d)
    lo2, hi2 = low*low//G, ceil_div(high*high, G)
    l = u = 0
    for j in range(P//2):
        l += 2*low//(2*j+1)
        u += ceil_div(2*high, 2*j+1)
        low = low*lo2//G
        high = ceil_div(high*hi2, G)
    # Remaining sum <= 2*w^(P+1)/(1-w^2) <= 3*w^(P+1).
    return F(l, G), F(u+3*high, G)


@lru_cache(maxsize=4096)
def log_bounds(b):
    b = F(b)
    require(b > 0, "log input")
    k = b.numerator.bit_length()-b.denominator.bit_length()
    r = b/F(2)**k
    if r < 1:
        r *= 2
        k -= 1
    a, z = log_small(r)
    L, U = log_small(F(2))
    return a+min(k*L, k*U), z+max(k*L, k*U)


def calibration(n, q, t, ell):
    M = 64*n
    L, U = log_bounds(1/(n*t))
    require(ell <= L and U-ell < F(1, M), "log construction")
    W = q*q/((1+q*q)*(3+q*q))
    require(U+F(3,8*n) <= W/(2*t) <= L+F(5,8*n), "calibration window")
    require(0 < q <= F(1,M**6) and W <= 2*M*t, "signal envelope")
    require(1 < L <= U <= M-1, "log envelope")


# Small exact real matrices. Check positivity by all principal minors.
def trace_product(A, B):
    return sum(a*B[j][i] for i, row in enumerate(A) for j, a in enumerate(row))


def det(A):
    v = range(len(A))
    return sum((-1)**sum(p[i] > p[j] for i, j in combinations(v, 2))
               * prod(A[i][p[i]] for i in v) for p in permutations(v))


def positive(A, strict=False):
    v = range(len(A))
    require(all(A[i][j] == A[j][i] for i in v for j in v), "symmetry")
    for k in range(1, len(A)+1):
        for S in combinations(v, k):
            d = det([[A[i][j] for j in S] for i in S])
            require(d > 0 if strict else d >= 0, "principal minor")


SIGNS = (1, -1)
B = (((F(3,8), F(1,8)), (F(1,8), F(1,8))),
     ((F(3,8), -F(1,8)), (-F(1,8), F(1,8))),
     ((F(1,4), F(0)), (F(0), F(3,4))))


def measurements():
    for b in B:
        positive(b, True)
    for i, j in product(range(2), repeat=2):
        require(sum(b[i][j] for b in B) == (i == j), "POVM normalization")
    # The span on real symmetric matrices is the entire three-dimensional space.
    require(det([[b[0][0], 2*b[0][1], b[1][1]] for b in B]) != 0, "Bloch span")


def source(q, t, delta, corrupt=False):
    x, z = 2*q/(1+q*q), (1-q*q)/(1+q*q)
    require(x*x+z*z == 1 and z >= F(1,2), "Bob vectors")
    d = 1-delta
    rA = [[F(1,2), z*(1-2*t)/2], [z*(1-2*t)/2, F(1,2)]]
    positive(rA, True)
    # Trace out the last qubit of the explicit state directly, splitting
    # the amplitudes into the two orthogonal environmental components.
    v = [1, q, 1, -q]
    w = [1, q, -1, q]
    R = [[d*((1-t)*v[i]*v[j]+t*w[i]*w[j])/(2*(1+q*q))
          +delta*rA[i//2][j//2]*(i%2 == j%2)/2 for j in range(4)]
         for i in range(4)]
    positive(R, delta > 0)
    require(sum(R[i][i] for i in range(4)) == 1, "unit trace")
    for i, j in product(range(2), repeat=2):
        require(sum(R[2*i+b][2*j+b] for b in range(2)) == rA[i][j], "fixed marginal")
    if delta:
        # Explicit nonzero perturbation along X tensor Z.
        R2 = [row[:] for row in R]
        eps = delta*(rA[0][0]-rA[0][1])/4
        for i in range(4):
            R2[i][i ^ 2] += (-1)**i*eps
        positive(R2, True)
        require(R2 != R and all(R2[i][j] == R[i][j] for i in range(4)
                                for j in range(4) if i//2 == j//2), "fiber direction")
        require(all(sum(R2[2*i+b][2*j+b] for b in range(2)) == rA[i][j]
                    for i,j in product(range(2), repeat=2)), "fiber trace")
    rows = []
    for i, a in enumerate(SIGNS):
        rho = [[2*R[2*i+h][2*i+k] for k in range(2)] for h in range(2)]
        row = tuple(trace_product(rho, b) for b in B)
        expected = ((2+d*z+a*d*x)/8, (2+d*z-a*d*x)/8, (2-d*z)/4)
        if corrupt:
            expected = expected[::-1]
        require(row == expected and min(row) > 0 and sum(row) == 1, "Born table")
        proj = [[1/(1+q*q), a*q/(1+q*q)], [a*q/(1+q*q), q*q/(1+q*q)]]
        require(trace_product(rho, proj) == 1-delta/2, "conditional projection")
        rows.append(row)
    Q = [(p+h)/2 for p, h in zip(*rows)]
    bias = [(p-h)/(p+h) for p, h in zip(*rows)]
    Wd = sum(p*r*r for p,r in zip(Q, bias))
    require(max(map(abs, bias)) <= q and sum(p*r for p,r in zip(Q,bias)) == 0, "bias")
    W = q*q/((1+q*q)*(3+q*q))
    require((1-2*delta)*W <= Wd == d*d*x*x/(4*(2+d*z)) <= W, "second moment")
    sd = isqrt(delta.numerator)*F(1, isqrt(delta.denominator))
    require(sd*sd == delta and (1-2*t)-2*sd/z-2*sd >= 1-2*(t+3*sd) > 0, "Gram budget")
    return rows, Wd, t+3*sd


def family_identities():
    # Interpolate the physical identities, independently varying q,t,delta.
    # Write p=1+q^2, V=2p+d(1-q^2). Entries of p*R_delta are polynomial,
    # of multidegree <= (2,1,1). A projector adds at most (2,0,0).
    # Clearing p and V in the row bias and second moment identities
    # below leaves degrees <= (8,2,3). We use at least degree+1 nodes on
    # each axis. Positivity checks on this grid alone are not extrapolated.
    for i,j,k in product(range(1,10),range(1,4),range(4)):
        q,t,delta = F(i,128), F(j,64), F(k*k,256**2)
        rows, wd, s = source(q,t,delta)
        d, p = 1-delta, 1+q*q
        V = 2*p+d*(1-q*q)
        for y, sg in enumerate((1,-1,0)):
            a,b = (row[y] for row in rows)
            require((a-b)*V == sg*2*d*q*(a+b), "row bias identity")
        require(wd*p*V == d*d*q*q, "moment identity")
        W = q*q/(p*(3+q*q))
        require((W-wd)*p*V*(3+q*q) ==
                q*q*delta*(2*p*(1+d)+d*(1-q*q)), "moment upper identity")
        require((wd-d*d*W)*p*V*(3+q*q) ==
                d*d*q*q*delta*(1-q*q), "moment lower identity")
        require(s == t+3*F(k,256), "parameter identity")
    print("PASS physical polynomial identities on a unisolvent 9 x 3 x 4 grid")


def direct_slacks(n, q, t, rows, Wd, s):
    # Stronger instance-specific tests, uniform in all shorter lengths.
    # Use exact one-step moment, then (1-r)^n >= 1-nr and log monotonicity.
    M = 64*n
    a, eta = F(1,M**3), F(1,M**4)
    r = max(abs((p-h)/(p+h)) for p,h in zip(*rows))
    Lminus = log_bounds((1-t)/((n-1)*t))[0]
    require((1-a)*2*t*(1-n*t)*Lminus > Wd/(1-n*r), "all shorter singletons")
    # k=2 and k=3 followed by two-step growth.
    for k in (2,3):
        require(a*t**k/(6*(n*t)**(k//2)) > Wd**k/(1-n*r), "higher moments")
    require(t*t/(n*t) > Wd**2, "higher growth")
    cmin = 1-2*n*s
    logmax = log_bounds(1/(n*s*(1-n*s)))[1]
    require(n*Wd*(1-n*r)-2*n*s*logmax/(cmin*(1-eta)) >= t/2, "positive curvature")
    require(t*eta**2/4 == F(1,4*M**24), "rate lower bound")


def entropy_term(p):
    if p == 0:
        return F(0), F(0)
    l, u = log_bounds(p)
    return -p*u, -p*l


def entropy(p):
    require(sum(p) == 1 and min(p) >= 0, "probability vector")
    return tuple(map(sum, zip(*(entropy_term(x) for x in p))))


def eve_entropy(c, bias):
    # Diagonalize the two-state mixture using its determinant and a
    # rational interval for the square root, then monotonicity of h.
    disc = c*c+(1-c*c)*bias*bias
    k = isqrt((G*G*disc.numerator)//disc.denominator)
    require(F(k,G)**2 <= disc < F(k+1,G)**2, "eigenvalue enclosure")
    l, u = (1-F(k+1,G))/2, (1-F(k,G))/2
    require(0 <= l <= u <= F(1,2), "small eigenvalue")
    return entropy((l,1-l))[0], entropy((u,1-u))[1]


def direct_gap(n, rows, s, eta):
    # Sum the full output law. This uses no entropy Hessian estimates.
    require(2 <= n <= 5, "small only")
    laws = [[prod(row[y] for y in key) for key in product(range(3), repeat=n)]
            for row in rows]
    c = (1-2*s)**n
    def diff(theta):
        b = entropy([((1+theta)*x+(1-theta)*y)/2 for x,y in zip(*laws)])
        e = eve_entropy(c, theta)
        return b[0]-e[1], b[1]-e[0]
    a, b, d = diff(0), diff(eta), diff(-eta)
    gap = a[0]-(b[1]+d[1])/2, a[1]-(b[0]+d[0])/2
    target = F(1, 4*(64*n)**24)
    require(gap[0] > target and gap[1]-gap[0] < target/10**12, "direct Jensen gain")


def local_identities():
    # Exact checks on an independent rational grid. After clearing p0^2
    # the two-plane trace identity has degree <=4 per variable, so five
    # distinct values per variable suffice by polynomial interpolation.
    for p, q, c, l in product(range(1,6), repeat=4):
        A = [[p,c],[c,q]]
        K = [[-2*c*l,p*l],[p*l,0]]  # original test multiplied by p
        AK = [[sum(A[i][k]*K[k][j] for k in range(2)) for j in range(2)]
              for i in range(2)]
        require(trace_product(AK,AK) == 2*p*p*(p*q-c*c)*l*l, "plane trace identity")
    # Exhaustive excitation/variation and classical product bases for 1..5.
    for n in range(1,6):
        ids = range(1 << n)
        H = [[(-1)**((a & b).bit_count()) for b in ids] for a in ids]
        for i, j in product(ids, repeat=2):
            require(sum(a*b for a,b in zip(H[i],H[j])) == (1 << n)*(i == j), "Walsh rank")
            require(all(H[i][k]*H[j][k] == H[i^j][k] for k in ids), "excitation moment")
        pairs = set()
        for a in ids:
            bits = [j for j in range(n) if a & (1 << j)]
            if len(bits) < 2:
                continue
            u = sum(1 << j for j in bits[::2])
            v = a ^ u
            require(not (u & v) and min(u.bit_count(),v.bit_count()) == len(bits)//2
                    and (u,v) not in pairs, "balanced entries")
            pairs.add((u,v))
    print("PASS plane trace polynomial, Walsh and balanced-entry checks")


def test(n):
    q, t, ell = parameters(n)
    calibration(n, q, t, ell)
    eta = F(1,(64*n)**4)
    for delta in (F(0),t**6):
        rows, Wd, s = source(q,t,delta)
        direct_slacks(n,q,t,rows,Wd,s)
        if n <= 5:
            direct_gap(n,rows,s,eta)
    print("PASS N =", n, "| both sources, calibration, all shorter bounds, positive witness"
          + (", direct entropy intervals" if n <= 5 else ""))


def controls():
    n = 3
    q,t,ell = parameters(n)
    rows, Wd, s = source(q,t,t**6)
    negative("doubled q", lambda: calibration(n,2*q,t,ell), "calibration window")
    negative("permuted data labels", lambda: source(q,t,t**6,True), "Born table")
    negative("indefinite effect", lambda: positive([[1,2],[2,1]]), "principal minor")
    negative("zero auxiliary bias", lambda: direct_gap(n,rows,s,F(0)), "direct Jensen gain")
    negative("excess virtual noise", lambda: direct_slacks(n,q,t,rows,Wd,2*s),
             "positive curvature")
    negative("false uniform slack", lambda: (Poly({1:1})-129).positive("ray bound"),
             "ray bound")


def main():
    envelopes()
    measurements()
    family_identities()
    local_identities()
    for n in (2,3,4,5,17,1009,2**64):
        test(n)
    if len(sys.argv) == 2 and sys.argv[1] == "--bad-certificate":
        q,t,ell = parameters(3)
        calibration(3,2*q,t,ell)
        raise RuntimeError("undetected invalid certificate")
    require(len(sys.argv) == 1, "unknown option")
    controls()
    print("PASS all checks and 6 required rejections")


if __name__ == "__main__":
    try:
        main()
    except Rejection as exc:
        print("FAIL:", exc, file=sys.stderr)
        sys.exit(1)
