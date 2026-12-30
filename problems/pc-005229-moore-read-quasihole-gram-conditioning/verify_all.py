"""Offline exact finite checks for the partial result PC-005229.

No file input, network, concurrency, external packages or floating point.
Run with python3 -I -B.  Negative controls perturb data passed to
the same checks as the positive examples.  See proof.md for the proof.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, isqrt, prod


class BadIdentity(Exception):
    pass


def require(ok, label):
    if not ok:
        raise BadIdentity(label)


def rejected(title, function):
    try:
        function()
    except BadIdentity as exc:
        print("REJECTED |", title, "|", str(exc))
        return
    raise RuntimeError("undetected mutation: " + title)


def bits(mask):
    return tuple(i for i in range(mask.bit_length()) if mask >> i & 1)


def sign(a, b):
    return (-1) ** sum((b & ((1 << j) - 1)).bit_count() for j in bits(a))


def clifford(m, remove_string=False):
    # Entries of a Majorana monomial are fourth roots i**phase.
    dim = 1 << m

    def step(j, state):
        q, odd = divmod(j, 2)
        phase = 0 if remove_string else 2 * (state & ((1 << q) - 1)).bit_count()
        phase += odd * (1 + 2 * ((state >> q) & 1))
        return state ^ (1 << q), phase % 4

    for i, j in product(range(2*m), repeat=2):
        for x in range(dim):
            a, p = step(i, x)
            b, q = step(j, x)
            y, r = step(j, a)
            z, s = step(i, b)
            require(y == z and (p+r-q-s) % 4 == 2*(i != j), "Clifford relation")
            if i == j:
                require(y == x and (p+r) % 4 == 0, "square")
    for word in range(1, 1 << (2*m)):
        counts = [0]*4
        for x in range(dim):
            y, p = x, 0
            for j in reversed(bits(word)):
                y, q = step(j, y)
                p += q
            if y == x:
                counts[p % 4] += 1
        require(counts[0] == counts[2] and counts[1] == counts[3], "trace pairing")
    # The spin-block squared-coefficient transform in eq. (7).
    for j in range(dim//2):
        require(sum((-1)**((j & k).bit_count()) for k in range(dim//2))
                == (dim//2 if j == 0 else 0), "Walsh orthogonality")


# Four holes chosen so the two square roots in the spin-block sum
# have rational ratio. The two coordinates below have metric diag(1,15)
# up to a common positive scalar, including the OPE normalization.
W = (0, 4, 16, 196)
Y = tuple(map(F, ("-14", "7", "28/3", "-28/5", "-4/11", "196/13")))
X = (F(-1), F(2))
splits = ((0, 2), (0, 3))


def P(t):
    return prod(t-w for w in W)


def root(t):
    v = P(F(t))
    g = F(isqrt(v.numerator), isqrt(v.denominator))
    require(g*g == v and g != 0, "sample square root")
    return g


def ab(q, t):
    return (prod(t-W[i] for i in splits[q]),
            prod(t-W[i] for i in range(4) if i not in splits[q]))


def K(q, t, u):
    if q == -1:
        return F(1, t-u)
    a, b = ab(q, t)
    c, d = ab(q, u)
    return F(a*d+b*c, 2*(t-u))


@lru_cache(None)
def pf(q, points):
    if not points:
        return F(1)
    return sum((-1)**(j-1)*K(q, points[0], points[j])
               * pf(q, points[1:j]+points[j+1:]) for j in range(1, len(points)))


def blocks(points):
    p, q = 8*pf(0, points), 7*pf(1, points)
    return p+q, p-q


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def mv(a, x):
    return tuple(dot(row, x) for row in a)


def mm(a, b):
    return tuple(tuple(dot(r, s) for s in zip(*b)) for r in a)


def cols(x, y):
    return tuple(zip(x, y))


def inv2(a):
    (p, q), (r, s) = a
    det = p*s-q*r
    require(det != 0, "independent input columns")
    return ((s/det, -q/det), (-r/det, p/det))


def pair_maps(metric=15):
    # Derive simultaneous two-hole evaluation maps from two probes
    # of explicit Pfaffians and test on all the other even sublists.
    require(F((W[0]-W[3])*(W[1]-W[2]), (W[0]-W[2])*(W[1]-W[3]))
            == F(7, 8)**2, "four-spin cross ratio")
    v = inv2(cols(blocks(()), blocks(X)))
    for a, b in combinations(W, 2):
        op = mm(cols(blocks((a, b)), blocks((a, b)+X)), v)
        c = F(prod(t-r for t in (a, b) for r in W if r != t), 4)
        require(mm(op, op) == ((-c, 0), (0, -c)), "ordered double evaluation")
        met = ((1, 0), (0, metric))
        require(mm(tuple(zip(*op)), mm(met, op)) == ((abs(c), 0), (0, metric*abs(c))),
                "unitary channel weights")
        for n in range(0, len(Y)+1, 2):
            for pts in combinations(Y, n):
                require(mv(op, blocks(pts)) == blocks((a, b)+pts), "spectator independence")


def add(a, b, scale=1):
    out = a.copy()
    for key, value in b.items():
        out[key] = out.get(key, 0)+scale*value
    return {i: x for i, x in out.items() if x}


def wedge(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if not (i & j):
                out[i | j] = out.get(i | j, 0)+sign(i, j)*x*y
    return {i: x for i, x in out.items() if x}


ONE = {0: F(1)}


def exterior_exp(a):
    power, result, r = ONE, ONE, 0
    while power:
        r += 1
        power = {i: x/r for i, x in wedge(power, a).items()}
        result = add(result, power)
    return result


def inverse(a):
    s = a[0]
    tail = add(ONE, a, -1/s)
    power, out = ONE, ONE
    while power:
        power = wedge(power, tail)
        out = add(out, power)
    return {i: x/s for i, x in out.items()}


def twoform(fun):
    return {(1 << i) | (1 << j): fun(t, u)
            for i, t in enumerate(Y) for j, u in enumerate(Y) if i < j}


def series(row, frozen=(), scaled=False):
    out = {}
    for mask in range(1 << len(Y)):
        if mask.bit_count() % 2:
            continue
        pts = tuple(Y[i] for i in bits(mask))
        coeff = dot(row, blocks(frozen+pts))
        if scaled:
            coeff /= prod(root(t) for t in pts)
        if coeff:
            out[mask] = coeff
    return out


def exterior_tests(half=F(1), damage_cross=False, wrong_sign=False):
    k0 = twoform(lambda t, u: half*K(0, t, u))
    minus_k = exterior_exp({i: -x for i, x in k0.items()})
    zero_row, row = (1, -15), (1, 2)
    require(dot(zero_row, blocks(())) == 0, "vacuum cancellation")
    vacuum = wedge(minus_k, series(row))
    require(max(i.bit_count() for i in vacuum) <= 2, "degree after residue subtraction")
    small = wedge(minus_k, series(zero_row, X))
    other = wedge(minus_k, series(row, X))
    require(small[0] != 0 and max(i.bit_count() for i in small) <= 4,
            "conditioned scalar and degree")
    transfer = wedge(other, inverse(small))
    require(max(i.bit_count() for i in transfer) <= 4, "bounded transfer degree")
    if damage_cross:
        transfer = {i: x for i, x in transfer.items() if i == 0}
    require(wedge(transfer, series(zero_row, X)) == series(row, X),
            "conditioned transfer")
    c = twoform(lambda t, u: K(-1, t, u))
    khat = twoform(lambda t, u: K(0, t, u)/(root(t)*root(u)))
    u = {i: x/prod(root(Y[j]) for j in bits(i)) for i, x in vacuum.items()}
    b = wedge(exterior_exp(add(khat, c, (1 if wrong_sign else -1))), u)
    require(wedge(exterior_exp(c), b) == series(row, scaled=True), "forward neutral kernel")
    require(wedge(series(row, scaled=True), inverse(b)) == exterior_exp(c),
            "reverse neutral kernel")
    # An independent rank-two update has sub-Pfaffians only through degree 2.
    rank2 = twoform(lambda t, u: t*u**3-u*t**3)
    require(exterior_exp(rank2) == add(ONE, rank2), "rank cutoff")



# A second implementation in the ordinary polynomial ring in four variables.
def mul(p, q):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            m = tuple(i+j for i, j in zip(a, b))
            out[m] = out.get(m, 0)+x*y
    return {m: x for m, x in out.items() if x}


def evaluate(p, z):
    return sum(x*prod(t**j for j, t in zip(a, z)) for a, x in p.items())


def wave(q):
    unit = {(0, 0, 0, 0): 1}
    z = [{tuple(int(i == j) for j in range(4)): 1} for i in range(4)]

    def factor(i, indices):
        return mul(add(z[i], unit, -W[indices[0]]), add(z[i], unit, -W[indices[1]]))

    result = {}
    for partner in (1, 2, 3):
        other = tuple(i for i in (1, 2, 3) if i != partner)
        pairs = ((0, partner), other)
        p = unit
        for i, j in combinations(range(4), 2):
            diff = add(z[i], z[j], -1)
            p = mul(p, diff)
            if (i, j) not in pairs:
                p = mul(p, diff)
            elif q != -1:
                a = splits[q]
                b = tuple(h for h in range(4) if h not in a)
                numerator = add(mul(factor(i, a), factor(j, b)),
                                mul(factor(i, b), factor(j, a)))
                p = mul(p, numerator)
        result = add(result, p, (-1)**(partner-1))
    if q == -1:
        return result
    return {a: F(x, 4) for a, x in result.items()}


def inner(p, q, fields=(8, 8, 8, 8)):
    return sum(x*q.get(a, 0)*prod(F(factorial(h), f**h) for f, h in zip(fields, a))
               for a, x in p.items())


def fuse(p, wrong_derivative=False):
    # Differentiate in variable zero, then identify variables 0 and 1.
    out = {}
    for (i, j, k, l), coeff in p.items():
        if i:
            key = (i+j-1, k, l)
            out[key] = out.get(key, 0)+(1 if wrong_derivative else i)*coeff
    return out


def physical(wrong_derivative=False):
    p0, p1, no = wave(0), wave(1), wave(-1)
    require(max(no) == (5, 4, 1, 0) and no[max(no)] == 1, "leading monomial")
    for q, p in enumerate((p0, p1, no)):
        label = (0, 1, -1)[q]
        for z in (Y[:4], Y[-4:], tuple(map(F, W)), X+Y[:2]):
            require(evaluate(p, z) == prod((x-y)**2 for x, y in combinations(z, 2))*pf(label, z),
                    "polynomial vs Pfaffian")
        f = fuse(p, wrong_derivative)
        for t, a, b in ((1, 2, 3), (3, 5, 7), (0, 11, 19)):
            rhs = ((P(t) if label >= 0 else 1)*(a-b)**2*K(label, a, b)
                   * (t-a)**4*(t-b)**4)
            require(evaluate(f, (t, a, b)) == rhs, "coincident derivative")
        # At a coincident pair, use relative and center orthonormal coordinates.
        # Relative degree one, derivative factor 1/sqrt(2), center t -> sqrt(2)t.
        require(0 < inner(f, f, (16, 8, 8)) <= 4*inner(p, p), "merged norm bound")
    plus = add({a: 8*x for a, x in p0.items()}, p1, 7)
    minus = add({a: 8*x for a, x in p0.items()}, p1, -7)
    aa, bb, ab0 = inner(plus, plus), inner(minus, minus), inner(plus, minus)
    require(aa*bb > ab0**2 and aa > 0, "physical Gram positivity")
    return inner(no, no), 15*(aa*bb-ab0**2)


def balancing(pair_exponent=8):
    for r in range(2, 15, 2):
        halves = list(combinations(range(r), r//2))
        require(len(halves) == comb(r, r//2), "enumeration")
        for i, j in combinations(range(r), 2):
            freq = F(sum(i in a and j in a for a in halves), len(halves))
            require(pair_exponent*freq + F(2, r-1) == 2, "balanced pair exponents")
            require(2*sum(i in a for a in halves) == len(halves), "single frequency")
        require(F(2, r-1)*comb(r, 2) == r, "linear loss")


def scaling(charge=F(1, 4), gaussian=F(1, 2)):
    # Symbolic log coefficients on the disk: U(r) = (r^2-1)/2.
    # The electric powers in |S|^2 are 2*(2*charge) per electron/hole.
    for m in range(2, 13):
        for n in (4, 32, 1024):
            a = n*(n-1)+4*charge*m*n+2*charge**2*comb(2*m, 2)-F(n, 2)-F(2*m, 16)
            base = n*(n-1)-F(n, 2)
            require(2*(a-base) == 2*m*n+F(m*(m-1), 2), "length power")
            require(2*charge*n == n*gaussian, "Gaussian cancellation")
            require(-2*m*2*charge*n == -m*n, "bulk intercept")
    # Disk mean r^2=1/2. The two-body coefficient of log W^2 is 4.
    require(2*F(-1, 4)-2*F(1, 2) == F(-3, 2), "energy baseline")
    for n in range(2, 102, 2):
        exps = sorted(x for j in range(n//2) for x in (4*j, 4*j+1))
        require(sum(exps) == n*(n-1)-n//2 and
                all(abs(x-2*j) <= 1 for j, x in enumerate(exps)), "Stirling mesh")


def analytic():
    # Exact identities used in the Taylor and exterior estimates.
    for t, u in combinations(Y, 2):
        a, b = ab(0, t)
        c, d = ab(0, u)
        require((a*d+b*c)**2-4*P(t)*P(u) == (a*d-b*c)**2, "double zero")
    for k in (1, 4, 8, 16, 32, 64):
        n = 2**k
        for power in (1, 5, 12, 40):
            # Taylor radius ratio <=1/2, uniform bound n**power.
            length = k*(power+10)+1
            require(F(2*n**power, 2**length) <= F(1, n**10), "Taylor tail")
        require(F(comb(n, 2)*n**2, n**10) <= F(1, n**6), "weighted error")
    for j in range(1, 13):
        # dyadic subdivision down to h=2^-j on side 8
        require(sum(F(2**i, 8) for i in range(j+4)) <= 2*2**j, "square count sum")


def exponent_budget(transfer=200):
    # Certify the last two exponent inequalities of Sect. 5 on M>=2.
    # The final inequality is weakened by setting 1/B_0 <= 1.
    # Low-to-high integer coefficients are shifted from M to M-2.
    polys = [
        (0, 0, -10, -60, transfer-90),
        (-5, -12, -24, 0, 1000-2*transfer),
    ]
    for p in polys:
        shifted = [sum(p[i]*comb(i, j)*2**(i-j) for i in range(j, len(p)))
                   for j in range(len(p))]
        require(shifted[0] > 0 and min(shifted) >= 0, "uniform exponent budget")


def main():
    print("PC-005229 | Partial Result | exact offline finite checks")
    for m in range(2, 6):
        clifford(m)
    print("PASS | Clifford, word traces and Walsh matrices | M=2..5")
    pair_maps()
    print("PASS | four-hole OPE maps | 6 pairs x 32 spectator sublists")
    exterior_tests()
    print("PASS | exterior expansions | conditioned inverse, neutral comparison, rank")
    z, det = physical()
    print("PASS | polynomial checks | N=4, Gaussian field 8, coincident derivatives")
    print("     | no-hole Z =", z)
    print("     | two-channel determinant without common scalar =", det)
    balancing()
    print("PASS | all balanced half-subsets | r=2,4,...,14")
    scaling()
    analytic()
    exponent_budget()
    print("PASS | scaling, energy, degree mesh, diagonal cancellation, Taylor bounds")
    print("PASS | coefficient certificate for final exponent inequalities on M>=2")
    rejected("omit parity strings", lambda: clifford(3, True))
    rejected("distort relative channel weight", lambda: pair_maps(14))
    rejected("double residue", lambda: exterior_tests(half=F(2)))
    rejected("discard conditioned exterior terms", lambda: exterior_tests(damage_cross=True))
    rejected("reverse Cauchy subtraction", lambda: exterior_tests(wrong_sign=True))
    rejected("drop derivative multiplier", lambda: physical(True))
    rejected("replace pair power 8 by 7", lambda: balancing(7))
    rejected("change quasihole charge", lambda: scaling(charge=F(1, 3)))
    rejected("halve squared hole Gaussian", lambda: scaling(gaussian=F(1, 4)))
    rejected("understate transfer exponent", lambda: exponent_budget(100))
    print("PASS | 10 negative controls rejected | no asymptotic or Lean certification")


if __name__ == "__main__":
    main()

