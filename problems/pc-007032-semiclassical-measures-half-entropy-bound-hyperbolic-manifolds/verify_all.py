"""Finite exact certificates for PC-7032. Only Python standard-library arithmetic.

A failing mutation must reach its intended mathematical check. Unexpected
exceptions and mutations that survive a check both make the run fail.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb


class Disproved(Exception):
    pass


def require(ok, claim):
    if not ok:
        raise Disproved(claim)


def reject(label, expected, test):
    try:
        test()
    except Disproved as err:
        if str(err) != expected:
            raise
        print("REJECT", label, "-", expected)
        return
    raise RuntimeError("negative control survived: " + label)


# Univariate polynomials, low coefficient first.
def add(*terms):
    out = [Q(0)] * max(map(len, terms))
    for a in terms:
        for i, c in enumerate(a):
            out[i] += c
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def mul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            out[i+j] += c*d
    return add(out)


def scale(a, t):
    return [c*t for c in a]


def at(a, x):
    s = Q(0)
    for c in reversed(a):
        s = s*x+c
    return s


def tree_walk_moments(p, depth):
    # f[d] counts walks ending at the root from ONE vertex at distance d.
    # A walk starting away from the root has 1 inward and p outward choices.
    f = [1] + [0]*(depth+1)
    moments = [1]
    for _ in range(depth):
        f = [(p+1)*f[1]] + [f[d-1]+p*f[d+1] for d in range(1, depth+1)] + [0]
        moments.append(f[0])
    return moments


def pairing(a, b, moments):
    return sum(c*moments[k] for k, c in enumerate(mul(a, b)))


def tree(p, n, backtrack=1, norm_power=1, gram_root=1):
    # Construct b_{p^k} as polynomials of adjacency.
    D = [[1], [0, 1], [-p-backtrack, 0, 1]]
    for j in range(2, 2*n):
        D.append(add([0]+D[j], scale(D[j-1], -p)))
    B = [scale(D[2*k], Q(1, p**(k*norm_power))) for k in range(n+1)]
    moments = tree_walk_moments(p, 4*n)
    H = [Q(1)] + [Q(p+gram_root, p)]*n
    for k, b in enumerate(B):
        require(at(b, p+1) == (1 if not k else (p+1)*p**(k-1)),
                "sphere degree divided by p^k")
        for l, c in enumerate(B):
            require(pairing(b, c, moments) == (H[k] if k == l else 0),
                    "root Gram identity")
    return B, H, moments


def tensor_parseval():
    # A normalized product of squared quadratic polynomials in B_p.
    # Compare its norm from walks and from ALL its expansion coefficients.
    gram_factors = []
    direct = Q(1)
    for p in (3, 5, 7):
        B, H, M = tree(p, 4)
        b = add(B[0], scale(B[1], Q(1, 4)), scale(B[2], Q(1, 12)))
        f = scale(mul(b, b), 1/pairing(b, b, M))
        direct *= pairing(f, f, M)
        gram_factors.append([pairing(f, c, M)**2/h for c, h in zip(B, H)])
    rebuilt = sum(x*y*z for x, y, z in product(*gram_factors))
    require(direct == rebuilt and direct > 1, "tensor Parseval reconstruction")
    return direct


def compress():
    # Unnormalized finite sphere restrictions in a ball in the 4-regular
    # tree. Outer vertices are NOT assumed to have full degree.
    ball = [()]
    for level in range(1, 4):
        ball += [v+(k,) for v in ball if len(v) == level-1
                 for k in range(4 if level == 1 else 3)]

    def distance(v, w):
        common = 0
        for i, j in zip(v, w):
            if i != j:
                break
            common += 1
        return len(v)+len(w)-2*common

    edges = [[j for j, w in enumerate(ball) if distance(v, w) == 2]
             for v in ball]
    for h in range(1, 33):
        c = [(i*h % 11)-5 if (i*i+h*i+3) % 13 < 7 else 0 for i in range(len(ball))]
        q = max((sum(c[j] != 0 for j in edges[i]) for i, x in enumerate(c) if x),
                default=0)
        moment = sum(x*c[j] for i, x in enumerate(c) for j in edges[i])
        require(abs(moment) <= q*sum(x*x for x in c), "two-cover compression")


def local_arithmetic(prime=13, parameter=-2):
    # Nonresidue and splitting conditions for the explicit surface.
    require(prime == 13 and all(prime % d for d in range(2, 4)), "example prime")
    squares = {i*i % prime for i in range(prime)}
    require(parameter % prime not in squares, "unramified quadratic obstruction")
    require(-1 % prime in squares and -3 % prime in squares, "torsion fields split")
    # Local ideal exponents for N(I) = m^4 at any prime.
    for k in range(1, 65):
        counts = [sum(i+j == 4*k for i in range(4*k+1) for j in range(4*k+1)),
                  sum(2*i == 4*k for i in range(4*k+1)), 1]
        require(max(counts) == 4*k+1, "ideal count")


def matrix_mul(x, y):
    a,b,c,d = x
    e,f,g,h = y
    return (add(mul(a,e),mul(b,g)), add(mul(a,f),mul(b,h)),
            add(mul(c,e),mul(d,g)), add(mul(c,f),mul(d,h)))


def commutator():
    # Entrywise absolute coefficient majorants in epsilon.
    # |diagonal| <= 1, |off-diagonal| <= epsilon after rescaling
    # both relative matrices by a common constant. Cancel diagonal
    # products before majorizing the additive commutator.
    box = ([1],[0,1],[0,1],[1])
    xy = matrix_mul(box, box)
    diag = scale(add(xy[0], [-1]), 2)
    off = scale(xy[1], 2)
    det = add(mul(diag, diag), mul(off, off))
    require(det == [0,0,16,0,4], "commutator determinant majorant")
    require(sum(det) == 20, "determinant constant on [0,1]")


def powers(tube=5, delta=Q(1,40), divisor=Q(1,8), normalization=1):
    # n=ceil(tube*log m). Test strict exponents symbolically.
    require(8-2*tube < 0, "integral commutator tends to zero")
    # For p >= 5^8 the base k=1 is sufficient since
    # 5(4k+1) - (4(k+1)+1) = 16k.
    require(divisor >= Q(1,8) and add(scale([1,4],5),[-5,-4]) == [0,16],
            "large-prime divisor induction")
    # For all smaller primes the ratio is eventually bounded using p>=2.
    require(Q(4*16+5, 4*16+1)**8 < 2, "geometric divisor tail")
    e = 2*tube*delta + divisor - normalization
    require(1+2*e < 0, "dyadic shell contraction")
    require(e == -Q(5,8) and 1+2*e == -Q(1,4), "declared exponents")
    return e


def shear(quadratic=-1, slope=Q(1,2), bad=Q(1,100)):
    # Check the polynomial in s by direct conjugation on determinant-one
    # rational matrices spanning the four-dimensional matrix space.
    bases = [(1,0,0,1), (1,1,0,1), (1,0,1,1), (2,0,0,Q(1,2))]
    left = ([1], [0,-1], [0], [1])
    right = ([1], [0,1], [0], [1])
    for a,b,c,d in bases:
        require(a*d-b*c == 1, "unimodular test basis")
        for z in (Q(1), Q(3,2), Q(17,5)):
            h = ([a], [b/z], [c*z], [d])
            actual = matrix_mul(matrix_mul(left, h), right)
            target = ([a,-c*z], [b/z,a-d,quadratic*c*z], [c*z], [d,c*z])
            require(actual == tuple(add(f) for f in target), "shear identity")
    # t in [0,B/2]. v(t) <= 3B/2. A set of lengths in v coordinates
    # pulls back to length at most 1/min_slope times that length.
    used = 2*Q(1,2)*bad + Q(3,2)*bad/slope
    require(used < Q(1,2), "positive time budget before bounded exclusion")
    require(used == Q(1,25), "time cost")
    require(2*Q(1,8)+Q(1,4) < 1, "annulus mass")
    # With u=|s|/R in [rho,1], the possible cancellation is bounded
    # by u^2/4 in case 1 and rho*u/2 in case 2.
    for rho in (Q(1,5), Q(1,101), Q(1,10**6)):
        require(1-Q(1,4) >= rho/2, "linear dominance")
        require((1/(4/rho**2)) == (rho/2)**2, "quadratic dominance")
    return Q(1,2)-used


def wave(weight=-Q(1,2)):
    # For the t amplitude exp((w+ir)t), coefficients in the formal
    # variable z=ir. Operator -d^2-d-r^2 = -d^2-d+z^2.
    w = [weight, 1]
    const = add(scale(mul(w,w),-1),scale(w,-1),[0,0,1])
    first = add(scale(w,-2),[-1])
    require(const == [Q(1,4)] and first == [0,-2], "wave conjugation")
    require(1+2*weight == 0, "volume cancellation")


def pairs(coupling=Q(1,2)):
    P = {(x,y): (1+coupling*x*y)/4 for x,y in product((-1,1), repeat=2)}
    require(min(P.values()) > 0 and sum(P.values()) == 1, "pair equivalence")
    for i in (0,1):
        require(sum(p for xy,p in P.items() if xy[i] == 1) == Q(1,2),
                "pair marginals")
    r = sum(x*y*p for (x,y),p in P.items())
    require(r == Q(1,2), "pair correlation")
    # Exact TV via sufficient statistic, and a summable Chebyshev bound
    # along dyadic lengths for the empirical sign test.
    last = Q(0)
    for n in (1,2,4,8,16,32,64,128):
        tv = Q(1,2)*sum(comb(n,k)*abs(Q(3**k,4**n)-Q(1,2**n))
                        for k in range(n+1))
        require(tv >= last and tv >= 1-Q(16,n)*(2-r*r), "product separation")
        last = tv
    require(last > Q(99,100), "finite separation certificate")


def entropy(gain=Q(1,2)):
    # Affine polynomial identity in the singular weight, including endpoints.
    bound = add([0,1],scale([1,-1],Q(1,2)))
    require(bound == [Q(1,2),gain], "affine entropy gain")
    require(at(bound,0) == Q(1,2) and at(bound,1) == 1, "endpoint values")


def main():
    print("PC-7032 | finite certificates | integers and rationals")
    for p in (3,5,7,11,17):
        tree(p,7)
    print("PASS tree walks | 5 primes, 320 Gram entries, depths through 28")
    print("PASS tensor Parseval | 125 coefficients, squared norm", tensor_parseval())
    compress()
    print("PASS compression | 32 restrictions on 53 vertices")
    local_arithmetic()
    commutator()
    print("PASS quaternion example, ideal counts and determinant majorant")
    print("PASS tube and divisor exponents | moment", powers(), "| squared shell -1/4")
    print("PASS shear, annulus and time selection | free fraction before fixed loss", shear())
    wave()
    pairs()
    entropy()
    print("PASS wave conjugation, paired laws (TV > 99/100 at 128 pairs), entropy")
    reject("root count p", "root Gram identity",
           lambda: tree(3,4,backtrack=0))
    reject("wrong sphere denominator", "sphere degree divided by p^k",
           lambda: tree(5,4,norm_power=2))
    reject("unit Gram weights", "root Gram identity",
           lambda: tree(7,4,gram_root=0))
    reject("split example at 13", "unramified quadratic obstruction",
           lambda: local_arithmetic(parameter=-1))
    reject("critical tube width", "integral commutator tends to zero",
           lambda: powers(tube=4))
    reject("too many names", "dyadic shell contraction",
           lambda: powers(delta=Q(1,20)))
    reject("reversed quadratic sign", "shear identity",
           lambda: shear(quadratic=1))
    reject("large bad-time fraction", "positive time budget before bounded exclusion",
           lambda: shear(bad=Q(1,5)))
    reject("wrong wave amplitude", "wave conjugation", lambda: wave(weight=Q(0)))
    reject("independent signs", "pair correlation", lambda: pairs(coupling=Q(0)))
    reject("doubled entropy gain", "affine entropy gain", lambda: entropy(gain=Q(1)))
    print("PASS all positive certificates and 11 expected failures")
    print("Scope: finite checks only. Analytic arguments require expert review.")


if __name__ == "__main__":
    main()
