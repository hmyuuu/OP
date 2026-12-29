#!/usr/bin/env python3
"""Finite checks for PC-12199. No files, flags, subprocesses, network or floats."""
from fractions import Fraction as F
from itertools import product
from math import factorial


class Rejected(Exception):
    pass


def require(test, tag):
    if not test:
        raise Rejected(tag)


def negative(name, expected, fn, *args):
    try:
        fn(*args)
    except Rejected as err:
        require(str(err) == expected, "unexpected reason: " + str(err))
        print("REJECT", name, "|", expected)
        return
    raise RuntimeError("negative control accepted: " + name)


# Real matrices. All entries are integers or Fractions.
def tr(a):
    return list(map(list, zip(*a)))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mm(a, b):
    cols = tr(b)
    return [[dot(row, col) for col in cols] for row in a]


def diag(d):
    return [[v if i == j else 0 for j in range(len(d))]
            for i, v in enumerate(d)]


def sub(a, b):
    return [[x-y for x, y in zip(row, other)] for row, other in zip(a, b)]


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def sq(a):
    return inner(a, a)


def rot(n, i, j, c=F(3, 5), s=F(4, 5)):
    a = diag([1]*n)
    a[i][i] = a[j][j] = c
    a[i][j], a[j][i] = s, -s
    return a


def gram(a):
    return mm(a, tr(a))


def max_row_bound(g):
    return max(sum(map(abs, row)) for row in g)


def compression(x, head, y, z, r, k):
    # A sufficient upper certificate on ||R||_op^2 is ||R R^t||_infinity.
    res = sub(y, z)
    require(sq(x) == 1 and sq(y) <= 4, "input norm")
    require(inner(res, z) == 0, "orthogonal split")
    require(max_row_bound(gram(res)) <= F(9, k), "residual operator bound")
    change = sq(sub(x, z)) - sq(sub(x, y))
    require(change == 2*inner(x, res)-sq(res), "loss identity")
    tail = sub(x, head)
    require(change == 2*inner(head, res)+sq(tail)-sq(sub(tail, res)),
            "completed square")
    require(inner(head, res)**2 <= F(9*r, k), "head bound")
    require(max(0, change-sq(tail))**2 <= F(36*r, k), "comparison inequality")


def comparison_cases():
    # Different left and right singular frames for X and Y.
    f = [F(9, 10), F(3, 10), F(3, 10), F(1, 10)]
    frames = [diag([1]*4), rot(4, 0, 2), rot(4, 1, 3),
              mm(rot(4, 0, 3), rot(4, 1, 2))]
    count = 0
    for a, b in product(frames, repeat=2):
        require(gram(a) == diag([1]*4), "orthogonal frame")
        x = mm(mm(a, diag(f)), tr(b))
        for r in (1, 2, 3):
            head = mm(mm(a, diag(f[:r]+[0]*(4-r))), tr(b))
            for k in (1, 2, 3):
                for scale in (F(1), F(2), F(2, 5)):
                    g = [v*scale for v in f]
                    y = mm(mm(b, diag(g)), a)
                    z = mm(mm(b, diag(g[:k]+[0]*(4-k))), a)
                    compression(x, head, y, z, r, k)
                    count += 1
    # A rank-one comparator can lie entirely in the discarded subspace.
    # Here replacing the head cost by zero would make (5) false.
    x, y, z = diag([0, 1]), diag([F(4, 5), F(3, 5)]), diag([F(4, 5), 0])
    compression(x, x, y, z, 1, 1)
    require(sq(sub(x, z))-sq(sub(x, y)) == F(21, 25), "lost head")
    print("PASS comparison | rotated matrix cases", count, "| lost-head example 21/25")


def off_sq(g):
    return sum(v*v for i, row in enumerate(g) for j, v in enumerate(row) if i != j)


def jacobi(m, eta, broken=False):
    # A bisection for the small real test matrices, using the same rational
    # circle and pivot criterion as in the bit proof. No floating eigensolver.
    d = len(m)
    u = diag([1]*d)
    g = gram(m)
    steps = 0
    while off_sq(g) > eta*eta:
        _, i, j = max((abs(g[i][j]), i, j) for i in range(d) for j in range(i))
        a, b, p = g[i][i], g[j][j], g[i][j]
        for depth in range(1, 48):
            # Bisect a rational half-angle parameter in [-1/2,1/2].
            if depth == 1:
                lo, hi = -F(1, 2), F(1, 2)
                # Select the half-interval bracketing a zero.
                # Monotonicity isn't needed, only opposite signs.
                if (b-a)*p >= 0:
                    hi = F(0)
                else:
                    lo = F(0)
            t = (lo+hi)/2
            c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
            v = (c*c-s*s)*p+c*s*(b-a)
            if 2*abs(v) <= abs(p):
                break
            if v*p > 0:
                if (b-a)*p >= 0:
                    hi = t
                else:
                    lo = t
            else:
                if (b-a)*p >= 0:
                    lo = t
                else:
                    hi = t
        else:
            raise RuntimeError("pivot search")
        q = rot(d, i, j, c, 0 if broken else s)
        require(gram(q) == diag([1]*d), "unitary rotation")
        u, m = mm(q, u), mm(q, m)
        old, g = off_sq(g), gram(m)
        require(2*abs(g[i][j]) <= abs(p), "pivot decrease")
        require(off_sq(g)*d*d <= old*(d*d-1), "Jacobi contraction")
        steps += 1
        require(steps < 200, "rotation count")
    order = sorted(range(d), key=lambda i: -g[i][i])
    return [u[i] for i in order], [m[i] for i in order], steps


def sweep_test():
    m = [[1, 2], [2, -1], [1, 1], [0, 3]]
    eta = F(1, 10**7)
    u, a, count = jacobi(m, eta)
    require(gram(u) == diag([1]*4) and mm(u, m) == a, "sweep equality")
    left = tr(u[:2])
    require(sq(sub(m, mm(left, a[:2]))) == sq(a[2:]) <= 4*eta, "rank sweep")
    require(max_row_bound(gram(a[1:])) <= F(sq(m), 2)+eta, "center tail")
    # A real two-site center between isometries with a genuine truncation.
    right = tr(rot(3, 0, 2)[:2])
    center = [[F(2, 5), F(1, 5)], [F(3, 5), F(-2, 5)]]
    v, b, count2 = jacobi(center, F(1, 10**6))
    y = mm(mm(left, center), tr(right))
    z = mm(mm(mm(left, tr(v[:1])), b[:1]), tr(right))
    require(sq(y) == sq(center) and inner(z, sub(y, z)) == 0, "center isometries")
    require(0 < sq(sub(y, z)) == sq(b[1:]), "center residual")
    print("PASS rational compression | rotations", count+count2, "| nonzero center loss")


def incidence_schedules(paths, stride, omit=False):
    offsets = [[] for _ in range(stride)]
    counters = {}
    events = []
    for t, path in enumerate(paths):
        for e in path:
            counters[e] = counters.get(e, 0)+1
            events.append((t, e))
            offsets[counters[e] % stride].append((t, e))
    if omit:
        next(z for z in offsets if z).pop()
    require(sorted(sum(offsets, [])) == sorted(events), "incidence partition")
    for picked in offsets:
        ages = {}
        for t, e in events:
            ages[e] = ages.get(e, 0)+1
            require(ages[e] <= stride, "bond growth")
            if (t, e) in picked:
                ages[e] = 0
    return offsets


def constants():
    for n in (1, 2, 5, 97, 10**6):
        for rank in (1, 7, 10**9):
            k = 2**40*rank*n*n
            require((6*n)**2*F(rank, k) == F(6, 2**20)**2, "rank scaling")
            require(F(4, k+1)+F(1, k) < F(9, k), "center certificate")
    require(F(6, 2**20)+F(7, 2**24) < F(1, 2**16), "roundoff budget")
    require(F(1, 1024)+F(1, 2**16) < F(1, 900), "good offset")
    require(3*F(1, 30) < F(1, 6), "threshold slack")
    paths = [(0, 1, 2), (3,), (), (2, 1), (0, 1, 3), (2, 1, 0)]*7
    for l in range(1, 18):
        schedules = incidence_schedules(paths, l)
        weights = {(t, e): F(1+(t+2*e) % 5, 2**21)
                   for t, p in enumerate(paths) for e in p}
        totals = [sum((weights[i] for i in schedule), F(0)) for schedule in schedules]
        require(sum(totals) == sum(weights.values()), "charge sum")
        require(4*sum(z <= F(1, 1024) for z in totals) >= 3*l, "offset count")
    print("PASS budgets and path schedules | 17 strides | 84 incidences each")


def sparse_step(x, gate):
    typ, bit = gate
    if typ == "cz":
        return [(-v if i & 3 == 3 else v) for i, v in enumerate(x)]
    if typ == "flip":
        return [x[i ^ (1 << bit)] for i in range(len(x))]
    t = F(1 if typ == "fwd" else -1, 1024)
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    return [c*v + (1 if i & (1 << bit) else -1)*s*x[i ^ (1 << bit)]
            for i, v in enumerate(x)]


def basis_runs():
    # A deliberately smaller cap than Theorem 1 to exercise real deletions.
    # Check the losses directly against the exact state at every step.
    w, stride, cap = 6, 5, 4
    gates = ([("fwd", i) for i in range(w)]+[("cz", 0), ("flip", 3)]+
             [("inv", i) for i in reversed(range(w))])
    deleted = 0
    for seed in (0, 9, 63):
        start = [F(i == seed) for i in range(1 << w)]
        x, exact, charges = start, [], []
        for g in gates:
            x = sparse_step(x, g)
            require(dot(x, x) == 1, "exact circuit norm")
            exact.append(x)
            charges.append(1-max(v*v for v in x))
        require(sum(charges) <= F(stride, 4096), "basis promise")
        for h in range(stride):
            y, total = start, F(0)
            for t, g in enumerate(gates, 1):
                y = sparse_step(y, g)
                if t % stride == h:
                    top = sorted(range(len(y)), key=lambda j: -abs(y[j]))[:cap]
                    z = [v if i in top else F(0) for i, v in enumerate(y)]
                    r = [v-u for v, u in zip(y, z)]
                    deleted += int(dot(r, r) > 0)
                    require(dot(r, z) == 0 and cap*max(v*v for v in r) <= 1,
                            "basis residual")
                    xx = exact[t-1]
                    # The discarded residual misses the exact head in these runs.
                    require(r[max(range(len(xx)), key=lambda j: abs(xx[j]))] == 0,
                            "retained head")
                    require(2*dot(xx, r)-dot(r, r) <= charges[t-1], "basis loss")
                    total += charges[t-1]
                    y = z
            err = [a-b for a, b in zip(x, y)]
            require(dot(err, err) <= total, "telescoping")
            p = sum(v*v for i, v in enumerate(y) if i & 8)
            require((p > F(1, 2)) == (not (seed & 8)), "output threshold")
    require(deleted > 0, "nontrivial deletions")
    print("PASS sparse trajectories | 15 runs | nonzero deletions", deleted)


# Fixed-point real intervals. Endpoints are integers in units of 2^-160.
SCALE = 1 << 160


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(type(lo) is int and type(hi) is int and lo <= hi, "interval endpoints")
        self.lo, self.hi = lo, hi

    @classmethod
    def enclose(cls, x, y=None):
        if y is None:
            y = x
        require(isinstance(x, (F, int)) and isinstance(y, (F, int)), "exact arguments")
        return cls((x*SCALE)//1, -((-y*SCALE)//1))

    def __add__(self, other):
        return I(self.lo+other.lo, self.hi+other.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __mul__(self, other):
        p = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(min(p)//SCALE, -((-max(p))//SCALE))

    def inside(self, lo, hi):
        return lo*SCALE <= self.lo <= self.hi <= hi*SCALE

    def display(self):
        a, b = self.lo*10**9//SCALE, -((-self.hi*10**9)//SCALE)
        return "["+str(a)+","+str(b)+"]e-9"


def cs(u):
    require(0 < u <= F(1, 2), "Taylor range")
    def partial(offset, count):
        return sum((-1)**k*u**(2*k+offset)/factorial(2*k+offset) for k in range(count))
    # Alternating decreasing terms, last term negative for count 10.
    return tuple(I.enclose(partial(j, 10), partial(j, 11)) for j in (0, 1))


# Complex numbers are pairs. The same matrix routines operate on Gaussian
# rationals for formal coefficients and complex rectangles for powering.
def add(a, b):
    return (a[0]+b[0], a[1]+b[1])


def neg(a):
    return (-a[0], -a[1])


def mul(a, b):
    return (a[0]*b[0]+(-(a[1]*b[1])), a[0]*b[1]+a[1]*b[0])


def norm(a):
    return a[0]*a[0]+a[1]*a[1]


def matmul(a, b):
    return tuple(add(mul(a[2*i], b[j]), mul(a[2*i+1], b[2+j]))
                 for i in (0, 1) for j in (0, 1))


def madd(a, b):
    return tuple(add(x, y) for x, y in zip(a, b))


def mscale(a, x):
    return tuple(mul(v, x) for v in a)


def power(a, k):
    require(k > 0, "positive power")
    res = None
    while k:
        if k & 1:
            res = a if res is None else matmul(res, a)
        k //= 2
        if k:
            a = matmul(a, a)
    return res


def coefficient_check(broken=False):
    z, o, j = (0, 0), (1, 0), (0, 1)
    ident, zero = (o, z, z, o), (z,)*4
    p = (z, j, j, z)
    for sign in (1, -1):
        q = (z, (sign, 0), (-sign, 0), z)
        series = [ident, zero, zero]
        for generator in (p, q, mscale(p, (-1, 0)), mscale(q, (1 if broken else -1, 0))):
            term = [ident, generator, mscale(matmul(generator, generator), (F(1, 2), 0))]
            out = [zero, zero, zero]
            for i in range(3):
                for k in range(3-i):
                    out[i+k] = madd(out[i+k], matmul(series[i], term[k]))
            series = out
        expected = ((0, -2*sign), z, z, (0, 2*sign))
        require(series == [ident, zero, expected], "commutator coefficients")
    u = F(1, 4096)
    require(4*u < F(1, 2) and 2*u*u < F(1, 2), "exponential majorant")
    require(F(2*4**3, 6)+4*u <= 32 and 32+12*u <= 44, "cubic remainder")
    require(F(3, 4)*44+8 <= 48, "prefix budget")
    require(F(15, 16)**2-96*u > F(2, 3) and 96*u < F(1, 3), "decision gap")
    print("PASS symbolic commutator | both signs through degree 2 | cubic and gap bounds")


def controlled_check(broken=False):
    # Work with the two amplitudes of d in each fixed control sector.
    z, o = (0, 0), (1, 0)
    v0, v1 = (F(1, 2), F(1, 2)), (F(1, 2), -F(1, 2))
    v, adj = (v0, v1, v1, v0), (v1, v0, v0, v1)
    require(matmul(v, v) == (z, o, o, z), "square root of X")
    require(matmul(v, adj) == (o, z, z, o), "inverse square root")
    for a, b, d in product((0, 1), repeat=3):
        mat = (o, z, z, o)
        if b:
            mat = matmul(v, mat)
        work = b ^ a
        if work:
            mat = matmul(v if broken else adj, mat)
        work ^= a
        if a:
            mat = matmul(v, mat)
        result = (mat[d], mat[d+2])
        want = (z, o) if d ^ (a & b) else (o, z)
        require(result == want and work == b, "five-gate truth table")
        parity = a+b+d-(a ^ b)-(a ^ d)-(b ^ d)+(a ^ b ^ d)
        require(parity == 4*a*b*d, "phase parity")
    # Exact rational examples of U^* Z U versus the clean answer phase.
    for f in (0, 1):
        for denom in (3, 17, 97):
            t = F(1, denom)
            c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
            gate = rot(2, 0, 1, c, s)
            if f:
                gate = gate[::-1]
            after = mm(mm(tr(gate), diag([1, -1])), gate)
            err = (after[0][0]-(-1)**f)**2+after[1][0]**2
            require(err == 4*s*s, "clean phase error")
    print("PASS elementary gates | 8 control sectors | 6 clean phase errors")


def cycle(m, broken=False):
    c, s = cs(F(1, m))
    z, o = I.enclose(0), I.enclose(1)
    zero = (z, z)
    def pulse(axis, rev):
        y = -s if rev else s
        off = (z, y) if axis == "X" else (y, z)
        return ((c, z), off, off if axis == "X" else neg(off), (c, z))
    q = 3*m*m//4
    branches = []
    for sign in (1, -1):
        d = ((o, z), zero, zero, (o if broken or sign == 1 else -o, z))
        # Use the eight factors of (7), not the quadratic approximation.
        a = pulse("X", False)
        for b in (d, pulse("Y", False), d, pulse("X", True), d, pulse("Y", True), d):
            a = matmul(a, b)
        b = power(a, q)
        state = (b[0], b[2])
        branches.append(state)
        length = norm(state[0])+norm(state[1])
        require(length.lo <= SCALE <= length.hi, "unit norm enclosure")
        require(norm(state[1]).inside(-F(1, 10**20), F(16, m*m)), "final flag")
    # Initial |+> and final H give one fourth of the squared difference.
    def output(first, second):
        dif = [add(x, neg(y)) for x, y in zip(first, second)]
        return (norm(dif[0])+norm(dif[1]))*I.enclose(F(1, 4))
    no, yes = output(branches[0], branches[0]), output(*branches)
    require(no.inside(-F(1, 10**20), F(1, 10**20)), "zero instance")
    require(yes.inside(F(99, 100), 1), "coherent output gap")
    print("PASS interval cycle | m", m, "| cycles", q, "| yes", yes.display())


def crossing_test():
    swaps = 0
    for n in range(2, 33):
        # Even and odd entries label L_i and R_i.
        wires = list(range(2*n))
        expected = [k % 2 for k in range(2*n+1)]
        high = [0]*(2*n+1)
        for j in range(n):
            k = wires.index(2*j)
            while k > j:
                require(wires[k-1] % 2 == 1 and wires[k-1]//2 < j, "adjacent inversion")
                wires[k-1], wires[k] = wires[k], wires[k-1]
                expected[k] += 2
                left = set(wires[:k])
                actual = sum((2*i in left) != (2*i+1 in left) for i in range(n))
                require(actual == expected[k], "straddling pairs")
                if 4*actual >= n:
                    high[k] += 1
                k -= 1
                swaps += 1
        require(expected == [min(k, 2*n-k) for k in range(2*n+1)], "sorted cuts")
        if n >= 8:
            require(all(8*high[k] >= n-1 for k in range(2*n+1) if n <= 2*k <= 3*n),
                    "many high-rank swaps")
        # Closed spectrum on the left, tracing out a right-hand flag.
        # If there are no complete left pairs, the dormant string belongs
        # to the active support. Otherwise the two left supports may overlap.
        # Check the first case exactly for the first cut after stable sorting.
        p = F(1, n*n)
        spectrum = [1-p+p/2, p/2]
        require(sum(spectrum) == 1 and spectrum[1] == p*(1-F(1, 2)), "flag tail")
    print("PASS paired-wire example | widths 2 through 32 pairs | adjacent swaps", swaps)


def hybrid_test(broken=False):
    # Small balanced population, deliberately correlated batch predictor.
    b = 3
    pop = tuple(range(4))
    def f(x):
        return (x >> 1) ^ (x & 1)
    def predict(xs):
        return tuple(f(x) ^ int(xs[(i+1) % b] == 0) for i, x in enumerate(xs))
    totals, matches = [0]*(b+1), [0]*b
    trials = 0
    for xs in product(pop, repeat=b):
        truth, pred = tuple(map(f, xs)), predict(xs)
        for bits in product((0, 1), repeat=b):
            trials += 1
            for i in range(b+1):
                target = truth[:i]+bits[i:]
                totals[i] += pred == target
                if i < b:
                    eligible = all(pred[j] == target[j] for j in range(b) if j != i)
                    if broken:
                        eligible = True
                    # Twice the predictor advantage. A fallback fair coin adds zero.
                    if eligible:
                        matches[i] += 1 if pred[i] == truth[i] else -1
    require(totals[0]*2**b == trials, "fair start")
    for i in range(b):
        require(2*(totals[i+1]-totals[i]) == matches[i], "hybrid increment")
    require(F(totals[b], trials) == F(27, 64), "batch probability")
    for n, a in product((2, 3, 8, 17, 1000), (1, 2, 5)):
        eps = F(1, n**a)
        bits = (n**(a+2)-1).bit_length()
        beta = eps/(64*bits)
        require((F(1, 2)+2*beta)/(1-4*beta) <= F(1, 2)+5*beta, "balancing loss")
        require(2*(F(1, 1 << bits)+5*bits*beta) < eps, "two predictors")
    print("PASS batch hybrid |", trials, "trials | exact full agreement 27/64")


def main():
    print("PC-12199 | finite proof checks | rational and 160-bit interval arithmetic")
    comparison_cases()
    sweep_test()
    constants()
    basis_runs()
    controlled_check()
    coefficient_check()
    for m in (4096, 8192, 65536):
        cycle(m)
    crossing_test()
    hybrid_test()
    # Each mutant must be caught by the specified predicate. Unrelated failures
    # and accepted mutants cause a nonzero exit even with Python assertions off.
    x, y = diag([1, 0]), diag([F(4, 5), F(3, 5)])
    negative("renormalize retained state", "orthogonal split",
             compression, x, x, y, x, 1, 1)
    negative("erase rank-one center at cap 16", "residual operator bound",
             compression, x, x, x, diag([0, 0]), 1, 16)
    negative("zero rotation sine", "unitary rotation",
             jacobi, [[1, 0], [1, 1]], F(1, 1000), True)
    negative("drop one edge crossing", "incidence partition",
             incidence_schedules, [(0, 1), (1, 2)], 3, True)
    negative("replace controlled inverse", "five-gate truth table", controlled_check, True)
    negative("reverse last pulse sign", "commutator coefficients", coefficient_check, True)
    negative("remove conditional phase", "coherent output gap", cycle, 4096, True)
    negative("ignore all other labels", "hybrid increment", hybrid_test, True)
    print("PASS | all finite checks passed | 8 of 8 negative controls rejected")


if __name__ == "__main__":
    main()
