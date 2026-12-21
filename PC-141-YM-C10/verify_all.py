"""Finite exact checks for block3/proof.md, using only the Python standard library."""
import sys
if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: do not use -O or -OO with this verifier")
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, comb


class Failure(Exception):
    pass


def require(test, label):
    if not test:
        raise Failure(label)


def reject(title, fn, expected):
    try:
        fn()
    except Failure as exc:
        require(str(exc) == expected, "mutation failed for an unintended reason")
        print("  REJECTED", title, "-", exc)
    else:
        raise Failure("mutation survived: " + title)


def series(x, n):
    return sum(x**k / factorial(k) for k in range(n+1))


def lower(cap=Q("0.27"), m=Q("0.051"), show=False):
    a, beta = Q(9, 200), 10
    w2, B = 20*a-a*a, 20*a
    t = Q(22, 27)
    require(series((2*t-1)*beta*cap, 6)*(1-t) > 1, "cap exponent")
    require((cap-2*m)/(beta*(2-cap))+m*m < Q("0.014") and cap > 2*m,
            "variance bound")
    require(w2 > 0 and B < 1 and 1-a == Q(".955"), "saddle box")
    def y(z):
        return (z+a*(1-m))**2-w2*(2*m-m*m)
    def p(z):
        return series(2*z-2, 5)-y(z)
    def dp(z):
        return 2*series(2*z-2, 4)-2*(z+a*(1-m))
    require(y(1-a) > Q(4, 5), "logarithm argument")
    require(4*series(-2*a, 3)-2 >= 1, "convexity")
    require(Q(".014")*B*Q(5, 4) <= Q(1, 2), "exponential linearization")
    points = list(map(Q, [".955", "1.060", "1.070", "1.090", "1.120", "1.200", "2"]))
    claimed_low = [29, 79, 141, 345, 862, 3676]
    claimed_high = [0, 0, 56, 162, 417, 1679]
    margins = []
    for i, (lo, hi) in enumerate(zip(points, points[1:])):
        if i == 0:
            x = Q("1.039")
            bound = p(x)-dp(x)**2/2
        else:
            require(dp(lo) > 0, "polynomial increasing")
            bound = p(lo)
        k = 2*a*(lo+20-20*m)-B*(cap-m)
        require(k > 0, "slope")
        loss = Q(".028")*max(Q(0), B-k*k/(2*(hi+a)**2+Q(2, 5)*w2))
        require(bound > loss, "twist interval gap")
        require(bound > Q(claimed_low[i], 100000) and loss <= Q(claimed_high[i], 100000),
                "published interval rounding")
        margins.append(bound-loss)
        if show:
            print("  interval", lo, hi, "P lower >", Q(claimed_low[i], 100000),
                  "loss <=", Q(claimed_high[i], 100000))
    return min(margins)


def upper(u=Q(".9757")):
    a, b = Q(".029"), Q(".027")
    slope = Q(9, 4)-6*a-8*b+96*(a*a+b*b)
    intercept = 8*a*a+48*b*b
    require(slope > 0 and intercept > 0 and 10*(slope+intercept) <= 21,
            "score slope and ceiling")
    require(Q(1, 16) > max(3*a, b)/2, "signed face grouping")
    require(1-Q(".73")**2 <= Q(".47"), "sine bound")
    h = 1-u*u
    l = u*u/(10*(slope*u+intercept))
    require(h >= l, "linear test would already exclude")
    gap = u*l*l-(2*h+4+Q(".47")*21*h/4)*(h-l)
    require(gap > Q(1, 10000), "cubic exclusion")
    require(Q(".97095")-Q(".00475") == Q(".9662") and
            Q(".97095")+Q(".00475") == u, "enclosure center")
    return slope, intercept, gap


# Represent a path as a tuple of (undirected link key, traversal sign) letters.
def inverse(word):
    return tuple((key, -sign) for key, sign in reversed(word))


def reduced(word):
    stack = []
    for key, sign in word:
        if stack and stack[-1] == (key, -sign):
            stack.pop()
        else:
            stack.append((key, sign))
    return tuple(stack)


def stencil(L, mutation=None):
    def step(p, d):
        k = abs(d)-1
        return p[:k]+((p[k]+(1 if d > 0 else -1)) % L,)+p[k+1:]
    def walk(p, steps):
        out = []
        for d in steps:
            q = step(p, d)
            out.append((((p if d > 0 else q), abs(d)), 1 if d > 0 else -1))
            p = q
        return p, tuple(out)
    root = (0,)*4
    dirs = (1, 2, -1, -2)
    central = walk(root, dirs)[1]
    records = {}
    def add(group, link, frame):
        key, sign = link
        require(key not in records, "distinct selected edges")
        require(key not in {e for e, _ in frame}, "own-link frame")
        records[key] = (group, sign, frame)
    corners = []
    p = root
    for i, d in enumerate(dirs):
        corners.append(p)
        add("C", central[i], central[:i])
        p = step(p, d)
    for i, d in enumerate(dirs):
        out = -dirs[(i+1) % 4]
        end, path = walk(corners[i], (out, d, -out))
        require(end == corners[(i+1) % 4], "detour endpoint")
        for j, letter in enumerate(path):
            frame = central[:i]+path[:j]
            if mutation == "frame" and (i, j) == (0, 1):
                frame = ()
            if mutation == "sign" and (i, j) == (0, 1):
                # Reach the opposite endpoint by the core side and an unselected bypass.
                letter = inverse((letter,))[0]
                frame = central[:i+1]+walk(corners[1], (3, -2, -3))[1]
            if mutation == "diverge" and (i, j) == (0, 1):
                frame = frame+(letter,)+inverse((letter,))
            add("D", letter, frame)
    for transverse in (3, -3, 4, -4):
        for i, d in enumerate(dirs):
            _, path = walk(corners[i], (transverse, d))
            add("F", path[1], central[:i]+path[:1])
    earlier = set()
    for key, (_, sign, frame) in records.items():
        p = root
        for (q, d), s in frame:
            require((q, d) not in records or (q, d) in earlier, "triangular frame")
            require(p == (q if s > 0 else step(q, d)), "continuous frame")
            p = step(p, d*s)
        q, d = key
        require(p == (q if sign > 0 else step(q, d)), "frame endpoint")
        earlier.add(key)
    require(Counter(g for g, _, _ in records.values()) == {"C": 4, "D": 12, "F": 16},
            "family sizes")
    # Enumerate every elementary square, independently of the intended geometry.
    degree, counts = Counter(), Counter()
    signed = []
    internal = 0
    for base in product(range(L), repeat=4):
        for a, b in combinations(range(1, 5), 2):
            _, word = walk(base, (a, b, -a, -b))
            marks = []
            for j, (key, s) in enumerate(word):
                if key not in records:
                    continue
                degree[key] += 1
                group, orientation, frame = records[key]
                eps = s*orientation
                # For a backward occurrence the generator is AFTER the letter.
                gap = (j+(eps < 0)) % 4
                marks.append((group, gap, eps, frame))
            coeff = sum({"C": Q(1, 16), "D": Q(29, 1000)**2,
                         "F": Q(27, 1000)**2}[g] for g, *_ in marks)
            for (g, i, e, B), (h, j, f, D) in combinations(marks, 2):
                pair = "".join(sorted((g, h)))
                counts[pair] += 1
                within = pair == "DD" and any(m[0] == "C" for m in marks)
                if "C" not in pair and not within:
                    continue
                first = (word+word)[i:i+(j-i)%4]
                second = (word+word)[j:j+4-len(first)]
                ok = not reduced(B+first+inverse(D)) or not reduced(D+second+inverse(B))
                if pair == "CD":
                    require(e*f == -1, "circulation")
                require(ok, "central transport contraction")
                if within:
                    require(e*f == 1, "detour transport")
                    internal += 1
                    continue
                require(e*f == (1 if pair == "CC" else -1), "circulation")
                coeff += {"CC": Q(1, 8), "CD": -Q(29, 2000), "CF": -Q(27, 2000)}[pair]
            if marks:
                require(coeff > 0, "positive grouped coefficient")
                signed.append(coeff)
    require(set(degree.values()) == {6} and len(degree) == 32, "lattice degree")
    require(counts == {"CC": 6, "CD": 12, "CF": 16, "DD": 16, "FF": 24},
            "pair census")
    require(internal == 12, "internal detour pairs")
    require(sum(signed)+24*Q(".029")**2 == upper()[0], "assembled slope")
    require(2*(4*Q(".029")**2+24*Q(".027")**2) == upper()[1], "assembled intercept")
    return len(signed), sorted(counts.items())


# Real block representation of complex matrices. A+iB maps to [[A,-B],[B,A]].
def make(n, fn):
    return tuple(tuple(Q(fn(i, j)) for j in range(n)) for i in range(n))


def plus(a, *rest):
    return make(len(a), lambda i, j: a[i][j]+sum(m[i][j] for m in rest))


def scale(k, a):
    return make(len(a), lambda i, j: k*a[i][j])


def star(a):
    return tuple(zip(*a))


def mul(a, *rest):
    for b in rest:
        a = make(len(a), lambda i, j: sum(a[i][k]*b[k][j] for k in range(len(a))))
    return a


def trace(a):
    return sum(a[i][i] for i in range(len(a)))/len(a)


def embed(n, re, im):
    return make(2*n, lambda i, j: re(i % n, j % n) if i//n == j//n else
                (1 if i >= n else -1)*im(i % n, j % n))


def matrices(n, omit_middle=False):
    zero = lambda i, j: 0
    unit = lambda i, j: int(i == j)
    J = embed(n, zero, unit)
    phases = [(3, 4, 5), (-5, 12, 13), (15, -8, 17), (7, 24, 25)]
    P = embed(n, lambda i, j: unit(i, j)*Q(phases[i][0], phases[i][2]),
              lambda i, j: unit(i, j)*Q(phases[i][1], phases[i][2]))
    if n > 1:
        rot = embed(n, lambda i, j: Q(3, 5) if i == j < 2 else unit(i, j),
                    lambda i, j: Q(4, 5) if {i, j} == {0, 1} else 0)
        P = mul(rot, P, star(rot))
    require(mul(P, star(P)) == embed(n, unit, zero), "unitary input")
    C = scale(Q(1, 2), plus(P, star(P)))
    S = scale(Q(-1, 2), mul(J, plus(P, scale(-1, star(P)))))
    S2 = mul(S, S)
    # Orthogonal Hermitian basis with reciprocal squared norms, no square roots.
    basis = []
    for i in range(n):
        basis.append((embed(n, lambda j, k: int(j == k == i), zero), Q(1)))
    for i, j in combinations(range(n), 2):
        basis.append((embed(n, lambda r, s: int({r, s} == {i, j}), zero), Q(1, 2)))
        basis.append((embed(n, zero, lambda r, s: int((r, s) == (i, j))-
                            int((r, s) == (j, i))), Q(1, 2)))
    linear = cubic = mixed = Q(0)
    for H, weight in basis:
        dP = mul(J, H, P)
        dS = scale(Q(-1, 2), mul(J, plus(dP, scale(-1, star(dP)))))
        d3 = plus(mul(dS, S2), mul(S2, dS))
        if not omit_middle:
            d3 = plus(d3, mul(S, dS, S))
        dC = scale(Q(1, 2), plus(dP, star(dP)))
        dSC = plus(mul(dS, C), mul(S, dC))
        mixed += weight*trace(mul(H, dSC))/n
        linear += weight*trace(mul(H, dS))/n
        cubic += weight*trace(mul(H, d3))/n
    require(linear == trace(C), "linear contraction")
    require(cubic == trace(C)*trace(S2)+trace(mul(C, S2))+trace(S)*trace(mul(C, S)),
            "cubic contraction")
    require(mixed == (1-2*trace(S2)+trace(C)**2-trace(S)**2)/2, "mixed contraction")
    return len(basis)


def compositions(k, n):
    if n == 1:
        yield (k,)
    else:
        for j in range(k+1):
            for rest in compositions(k-j, n-1):
                yield (j,)+rest


def simplex(wrong_scale=False):
    # Check Taylor coefficients of E exp(N t <p,h>) from Dirichlet moments
    # against divided differences on distinct knots, for several dimensions.
    cases = 0
    for n in range(2, 7):
        h = [Q(j*j-2, 3) for j in range(n)]
        scale_n = n-1 if wrong_scale else n
        for m in range(9):
            a = Q(0)
            for powers in compositions(m, n):
                moment = Q(factorial(n-1), factorial(n+m-1))
                coeff = Q(1)
                for x, k in zip(h, powers):
                    moment *= factorial(k)
                    coeff *= (scale_n*x)**k / factorial(k)
                a += coeff*moment
            b = Q(0)
            for j, x in enumerate(h):
                term = x**(n+m-1)
                for i, y in enumerate(h):
                    if i != j:
                        term /= x-y
                b += term
            b *= Q(factorial(n-1)*n**m, factorial(n+m-1))
            require(a == b, "simplex normalization")
            cases += 1
    return cases


def main():
    print("PC-141 / YM-C10 | exact arithmetic | one process, one thread")
    print("Finite checks only. The analytic argument requires expert review.")
    print("PASS lower certificate, smallest exact margin =", lower(show=True))
    slope, intercept, gap = upper()
    print("PASS score slope =", slope, "intercept =", intercept)
    print("PASS cubic margin =", gap, "> 1/10000")
    for side in (5, 6, 7, 9):
        faces, pairs = stencil(side)
        print("PASS L =", side, "incident faces =", faces, "pairs =", pairs)
    print("PASS matrix identities, basis sizes =", [matrices(n) for n in range(1, 5)])
    print("PASS simplex series coefficients =", simplex())
    print("PASS six-link pairs, parallel and perpendicular counts =", detours())
    print("PASS Hermitian and skew projections and cross terms =", projection_tests())
    print("PASS normal ordering coefficients =", ordering())
    print("PASS derivative signs =", cut_sign())
    print("PASS mean certificate, reflection and final margins =", mean_bounds())
    print("Negative controls (expected failures)")
    reject("smaller cap cutoff", lambda: lower(cap=Q(".26")), "cap exponent")
    reject("stronger lower endpoint", lambda: lower(m=Q(".050")), "twist interval gap")
    reject("stronger upper endpoint", lambda: upper(u=Q(".97565")), "cubic exclusion")
    reject("missing frame prefix", lambda: stencil(5, "frame"), "frame endpoint")
    reject("own-link frame", lambda: stencil(5, "diverge"), "own-link frame")
    reject("detour reversal and bypass", lambda: stencil(5, "sign"), "central transport contraction")
    reject("missing middle derivative", lambda: matrices(3, True), "cubic contraction")
    reject("changed exponent scale", lambda: simplex(True), "simplex normalization")
    reject("cancelling opposite derivatives", lambda: cut_sign(True), "opposite cut signs")
    reject("omitting one ordered pair", lambda: mean_bounds(cross=11), "commutator budget")
    reject("stronger mean endpoint", lambda: mean_bounds(U=Q(".9663")), "mean Q bound")
    reject("wrong projection factor", lambda: projection_tests(True), "Hermitian norm")
    print("PASS all finite checks and 12 negative controls")
    print("Limiting mean interval [0.9662, 0.9757], width 0.0095")


def detours():
    counts = Counter()
    for L in (5, 6, 7, 9):
        def edges(p, steps):
            for d in steps:
                q = tuple((v+(1 if d > 0 else -1)*(i == abs(d))) % L
                          for i, v in enumerate(p, 1))
                yield (p if d > 0 else q, abs(d))
                p = q
        incident = Counter()
        for pos in product(range(L), repeat=4):
            for i, j in combinations(range(1, 5), 2):
                face = list(edges(pos, [i, j, -i, -j]))
                for pair in combinations(face, 2):
                    incident[frozenset(pair)] += 1
        for d, e in combinations((2, -2, 3, -3), 2):
            path = list(edges((0,)*4, (d, 1, -d, e, -1, -e)))
            require(len(set(path)) == 6, "detour simplicity")
            count = sum(incident[frozenset(pair)] for pair in combinations(path, 2))
            require(count == (6 if d == -e else 8), "detour census")
            counts[count] += 1
    return sorted(counts.items())


def mean_bounds(U=Q(".9662"), cross=12):
    slope, intercept, _ = upper()
    l, b, eta = Q(".949"), Q(".9757"), Q("5.86")
    require(10*(slope*b+intercept) < Q("20.04"), "limiting score bound")
    require(6*(l+Q(".73"))-9*(1-Q(".73")**2) > eta, "variance penalty")
    diagonal = sum(comb(4, k)*Q(2, 10)**(k-1) for k in range(1, 5))
    six = Q(10*(6*6+2*8), 36)
    require(six/(1+six) == Q(130, 139) < Q(".968")**2, "six-link Cauchy")
    M = 4*diagonal+cross*Q(".968")
    require(diagonal == Q("5.368") and M == Q("33.088"), "commutator budget")
    def g(x):
        return x-Q(3, 2)*(1-x*x)
    require(g(l) > 0 and g(b) < 1 and 1+3*b < 4, "Jensen polynomial")
    du = 1+10*(eta*(l+b)-8/Q("20.04"))/(1+eta)
    require(du > 16, "Q derivative")
    bound = U-10*(eta*(1-(l+b)*U+l*b)+g(U)**2/Q("20.04"))/(1+eta)
    q, r = Q(".34528"), Q(".316")
    require(0 < bound < q, "mean Q bound")
    first = r*r-(4*U-2*r)*(q-r)
    second = (4*U-r)**2-q*(M+4*U-2*r)
    require(4*l-r > q and 8*(4*U-r) < du*(M+4*l-2*r), "elimination signs")
    require(first > Q(".005") and second > Q(".05"), "mean exclusion")
    return str(first), str(second)


def ordering():
    def fall(x, k):
        return comb(x, k)*factorial(k) if x >= k else 0
    # On polynomials b=d/dx and b*=x. Apply the two sides to each monomial.
    count = 0
    for m, n, j in product(range(9), repeat=3):
        direct = fall(n+j, m)
        normal = sum(comb(m, k)*comb(n, k)*factorial(k)*fall(j, m-k)
                     for k in range(min(m, n)+1))
        require(direct == normal, "normal ordering")
        count += 1
    return count


def cut_sign(wrong=False):
    # Exact scalar coherent vectors for X=1 and Y=3/5+4i/5.
    # Work after dividing out K. The generator is phase translation.
    # p(Z)=Im(Z), t=5. Compute BOTH end derivatives of the real dot product.
    t = 5
    X, Y = (Q(1), Q(0)), (Q(3, 5), Q(4, 5))
    dot = lambda x, y: x[0]*y[0]+x[1]*y[1]
    tangent = lambda x: (-x[1], x[0])
    dx, dy = t*dot(tangent(X), Y), t*dot(X, tangent(Y))
    require(dx == -dy and dx != 0, "kernel derivative")
    d_mixed = t*dot(tangent(X), tangent(Y))+dx*dy
    require(d_mixed == t*dot(X, Y)-t*t*(X[1]*Y[0]-X[0]*Y[1])**2, "mixed kernel")
    # Symmetrize the derivative of p(X)K against p(Y) times derivative of K.
    adj = (X[0]+Y[0]+X[1]*dx+Y[1]*dy)/2
    lowering = (Y[1]*dx+X[1]*dy)/2
    claimed = (X[0]+Y[0])/2 + (0 if wrong else (X[1]-Y[1])*dx)
    require(adj-lowering == claimed, "opposite cut signs")
    return "distinct left and right terms"


def projection_tests(wrong=False):
    # Matrix units on a four-factor word at identities. After insertion,
    # a nonzero product is one matrix unit times a power of i. Count the
    # unnormalized HS norm of its Hermitian imaginary part, also for reversals.
    count = 0
    for n in (1, 2, 3):
        for k in range(1, 5):
            # Enumerate the chain of k+1 indices. Non-chains give zero.
            for signs in product((-1, 1), repeat=k):
                total2 = 0
                for chain in product(range(n), repeat=k+1):
                    for choices in product((0, 1), repeat=k):
                        phase = sum(c*s for c, s in zip(choices, signs)) % 4
                        if chain[0] != chain[-1]:
                            total2 += 1
                        elif phase % 2:
                            total2 += 2
                require(total2 == 2**k*n**(k+int(not wrong)), "Hermitian norm")
                count += 1
    # Polarize at two different three-link complements A,B.
    for n in (2, 3):
        A = embed(n, lambda i, j: int(i == j), lambda i, j: 0)
        B = embed(n, lambda i, j: Q(3, 5)*int(i == j),
                  lambda i, j: Q(4, 5)*int(i == j))
        J = embed(n, lambda i, j: 0, lambda i, j: int(i == j))
        def imag(z):
            return scale(Q(-1, 2), mul(J, plus(z, scale(-1, star(z)))))
        observed = 0
        for i, j in product(range(n), repeat=2):
            E = embed(n, lambda r, s: int(r == i and s == j), lambda r, s: 0)
            for H in (E, mul(J, E)):
                observed += n*trace(mul(imag(mul(H, A)), imag(mul(H, B))))
        require(observed == n*n*trace(mul(star(A), B)), "shared-link cross term")
        count += 1
    return count


if __name__ == "__main__":
    main()
