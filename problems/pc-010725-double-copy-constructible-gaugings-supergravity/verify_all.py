"""Exact finite checks for the filtered E7(7) result. Python stdlib only."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product


class Rejected(Exception):
    pass


def require(test, reason):
    if not test:
        raise Rejected(reason)


def add(x, y, c=1):
    for k, v in y.items():
        t = x.get(k, 0) + c * v
        if t:
            x[k] = t
        else:
            x.pop(k, None)
    return x


def mix(coeff, basis):
    out = {}
    for k, c in coeff.items():
        add(out, basis[k], c)
    return out


def dot(x, y):
    if len(x) > len(y):
        x, y = y, x
    return sum(v*y.get(k, 0) for k, v in x.items())


def transpose(m):
    return {(j, i): v for (i, j), v in m.items()}


def bracket(a, b):
    out = Counter()
    for x, y, sign in [(a, b, 1), (b, a, -1)]:
        rows = defaultdict(list)
        for (j, k), w in y.items():
            rows[j].append((k, sign*w))
        for (i, j), v in x.items():
            for k, w in rows[j]:
                out[i, k] += v*w
    return {k: v for k, v in out.items() if v}


def echelon(rows):
    piv = {}
    for row in rows:
        r = dict(row)
        while r:
            j = min(r)
            if j in piv:
                add(r, piv[j], -r[j])
            else:
                piv[j] = {k: Q(v)/r[j] for k, v in r.items()}
                break
    return piv


def kernel(rows, size):
    piv = echelon(rows)
    basis = []
    for j in range(size):
        if j not in piv:
            v = {j: 1}
            for k in sorted(piv, reverse=True):
                z = -dot(piv[k], v)
                if z:
                    v[k] = z.numerator if z.denominator == 1 else z
            basis.append(v)
    return basis


def parity(a):
    return (-1)**sum(u > v for u, v in combinations(a, 2))


pairs = list(combinations(range(8), 2))
h = (1, 1, 0, 0, 0, 0, -1, -1)
wt = [s*(h[i]+h[j]) for s in (1, -1) for i, j in pairs]
K = [i for i in range(56) if wt[i] == -2]
S = [i for i in range(56) if wt[i] == -1]
B = [i for i in range(56) if wt[i] == 0]


def dual(i):
    return (i+28) % 56


def sign(i):
    return 1 if i < 28 else -1


def sl(a, b):
    m = {}
    for j, p in enumerate(pairs):
        if b in p and (a == b or a not in p):
            q = tuple(a if t == b else t for t in p)
            i = pairs.index(tuple(sorted(q)))
            m[i, j] = parity(q)
            m[j+28, i+28] = -parity(q)
    return m


def form(u):
    v = tuple(i for i in range(8) if i not in u)
    m = {}
    for t, off, s in [(u, 0, 1), (v, 28, parity(u+v))]:
        for p in combinations(t, 2):
            q = tuple(i for i in t if i not in p)
            m[pairs.index(p)+off, pairs.index(q)+28-off] = s*parity(p+q)
    return m


def generators():
    g = [sl(a, b) for a in range(8) for b in range(8) if a != b]
    g += [add(sl(i, i), sl(i+1, i+1), -1) for i in range(7)]
    g += [form(u) for u in combinations(range(8), 4)]
    by = defaultdict(list)
    for m in g:
        d, = {wt[i]-wt[j] for i, j in m}
        require(all(m.get((dual(j), dual(i))) == -v*sign(i)*sign(j)
                    for (i, j), v in m.items()), "symplectic generator")
        by[d].append(m)
    require([len(by[d]) for d in range(-2, 3)] == [10, 32, 49, 32, 10],
            "grading dimensions")
    require(len(echelon(g)) == 133, "independent generators")
    return by


def filtered(g, d):
    # Sparse tensor keys are (input, matrix row, matrix column).
    cols, eq = [], defaultdict(Counter)
    for x, weight in enumerate(wt):
        for m in g[weight+d]:
            n = len(cols)
            cols.append({(x, i, j): a for (i, j), a in m.items()})
            for (i, j), v in m.items():
                eq[tuple(sorted((x, j, dual(i))))][n] += v*sign(i)
                if i == x:
                    eq[(j,)][n] += v
    rows = [{k: v for k, v in e.items() if v} for e in eq.values()]
    require(len(cols) == {2: 810, 3: 224, 4: 20}[d], "column count")
    return [mix(v, cols) for v in kernel(rows, len(cols))]


def part(t, x):
    return {(i, j): v for (y, i, j), v in t.items() if y == x}


def restrict(t, rows, cols):
    return {k: v for k, v in t.items() if k[1] in rows and k[2] in cols}


def traceflip(t):
    return {(x, j, i): v for (x, i, j), v in t.items()}


def potential(t, u, c=7):
    return dot(t, u) + c*dot(t, traceflip(u))


def gl_basis():
    a, b = K
    unit = {(i, i): Q(-v, 2) for i, v in enumerate(wt) if v}
    diag = {}
    for j in range(8):
        add(diag, sl(j, j), Q(1 if h[j] else -1, 2))
    return {(a, b): form((0, 1, 6, 7)), (b, a): form((2, 3, 4, 5)),
            (a, a): mix({0: Q(1, 2), 1: Q(1, 2)}, [unit, diag]),
            (b, b): mix({0: Q(1, 2), 1: Q(-1, 2)}, [unit, diag])}


def project(t, gl):
    l, m = {}, {}
    for x in K:
        a = part(t, x)
        b = mix({k: a[k] for k in gl if k in a}, gl)
        add(l, {(x, i, j): v for (i, j), v in b.items()})
        add(m, {(x, i, j): v for (i, j), v in add(a, b, -1).items()})
    return l, m


def tensor_slice(t, domain):
    return {k: v for k, v in t.items() if k[0] in domain}


def completion_check(g, basis, gl):
    # Record b_i times each unit axis as (coordinate, sign).
    axes = [[], []]
    a, b = K
    for z in g[2]:
        for j, k, eps in [(0, b, -1), (1, a, 1)]:
            one, = [(row, eps*v) for (row, col), v in z.items() if col == k]
            axes[j].append(one)
    require(sorted(row for block in axes for row, _ in block) == B, "tensor axes")
    for t in basis:
        _, m = project(t, gl)
        for s, k, i in product(S, K, S):
            require(t.get((s, i, k), 0) == -t.get((k, i, s), 0),
                    "spin completion")
        for j, block in enumerate(axes):
            f = t.get((a, K[j], b), 0)
            for col, v in block:
                for n, (row, u) in enumerate(block):
                    r, w = axes[1][n]
                    actual = t.get((col, r, a), 0)*v*w
                    expected = (-1)**j*m.get((K[1-j], row, col), 0)*u*v
                    if row == col:
                        expected += Q(f, 2)
                    require(actual == expected, "tensor completion")


def check_potential(basis, gl, coeff=7):
    info = []
    a, b = K
    for t in basis:
        l, m = project(t, gl)
        f = {i: t[a, i, b] for i in K if (a, i, b) in t}
        expected = {}
        for i, c in f.items():
            expected[a, i, b], expected[b, i, a] = c, -c
        require(restrict(t, K, K) == expected, "alternating GL2")
        info.append((t, m, f, add(dict(m), traceflip(m))))
    for n, (t, m, f, sym) in enumerate(info):
        for u, p, r, h2 in info[:n+1]:
            require(potential(t, u, coeff) == Q(7, 2)*dot(sym, h2)+126*dot(f, r),
                    "polarized potential")
    require(len(echelon([tensor_slice(t, K) for t in basis])) == 92,
            "degree two injectivity")
    require(len(echelon([add(dict(sym), {(100, i, 0): v for i, v in f.items()})
                         for _, _, f, sym in info])) == 52, "potential rank")


def lift_builder(basis):
    piv = {}
    for t in basis:
        r = tensor_slice(t, K)
        x = dict(t)
        while r:
            j = min(r)
            if j in piv:
                a, b = piv[j]
                c = r[j]
                add(r, a, -c)
                add(x, b, -c)
            else:
                c = Q(1)/r[j]
                piv[j] = mix({0: c}, [r]), mix({0: c}, [x])
                break

    def lift(pair):
        r = {(k, i, j): v for k, m in zip(K, pair) for (i, j), v in m.items()}
        out = {}
        while r:
            j = min(r)
            require(j in piv, "lift preimage")
            a, b = piv[j]
            c = r[j]
            add(r, a, -c)
            add(out, b, c)
        return {k: int(v) if v == int(v) else v for k, v in out.items()}
    return lift


def rotation(a, b):
    return add(sl(a, b), sl(b, a), -1)


def compact_cartan(w):
    def eta(x, y):
        return sum(v*sign(i)*y.get((dual(i), K[1]), 0)
                   for (i, j), v in x.items() if j == K[0])
    # First diagonalize the split form on grade +2. Rotate pairs of
    # axes of the same signature so that each SO(5) has two planes.
    c = []
    for e in (1, -1):
        axes = [add(dict(x), y, e*eta(x, y))
                for x, y in combinations(w, 2) if eta(x, y)]
        require(len(axes) == 5 and all(eta(z, z) == 2*e for z in axes),
                "signature axes")
        for i in (0, 2):
            x, y = axes[i:i+2]
            r = mix({0: Q(1, 2)}, [bracket(x, transpose(y))])
            require(add(dict(r), transpose(r)) == {}, "compact axis")
            require(bracket(r, y) == x and bracket(r, x) == mix({0: -1}, [y]),
                    "unit angular velocity")
            c.append(r)
    require(all(not bracket(x, y) for x, y in combinations(c, 2)), "Cartan")
    return c


def twists(q, cartan):
    out = []
    for a, b, c, d in zip(*q):
        row = (a+b, a-b, c+d, c-d)
        out.append(mix(dict(enumerate(row)), cartan))
    return out


def closed(t):
    mats = [part(t, x) for x in range(56)]
    for x, a in enumerate(mats):
        if not a:
            continue
        for y, b in enumerate(mats):
            rhs = mix({i: v for (i, j), v in a.items() if j == y}, mats)
            require(bracket(a, b) == rhs, "embedding equivariance")


def local(t):
    mats = [part(t, x) for x in range(56)]
    z = Counter()
    for x, a in enumerate(mats):
        for i, v in a.items():
            for j, w in mats[dual(x)].items():
                z[i, j] += sign(x)*v*w
    require(not any(z.values()), "mutual locality")


def ranks(t):
    a = [part(t, i) for i in S]
    return (len(echelon([part(t, i) for i in K])),
            len(echelon(a)),
            len(echelon([part(t, i) for i in B])),
            len(echelon(bracket(x, y) for x, y in combinations(a, 2))))


examples = [
    ((0, 0), (0, 0), (0, 0), (0, 0)),
    ((3, 0), (0, 0), (0, 0), (0, 0)),
    ((1, 0), (1, 0), (0, 0), (0, 0)),
    ((1, 0), (0, 1), (0, 0), (0, 0)),
    ((1, 0), (0, 1), (1, 0), (0, 0)),
    ((1, 0), (0, 1), (1, 2), (2, -1)),
]


def flux(t):
    return {i: t[K[0], i, K[1]] for i in S if (K[0], i, K[1]) in t}


def act(n, t):
    # infinitesimal change of duality frame
    mats = [part(t, x) for x in range(56)]
    out = {}
    for x, m in enumerate(mats):
        b = bracket(n, m)
        add(b, mix({i: v for (i, j), v in n.items() if j == x}, mats), -1)
        add(out, {(x, i, j): v for (i, j), v in b.items()})
    return out


def shift_check(g, t, pair, expected):
    changes = []
    for n in g[1]:
        v = {}
        for a, b, c in [(0, 1, -1), (1, 0, 1)]:
            for (i, j), z in pair[a].items():
                if (j, K[b]) in n:
                    add(v, {i: z*n[j, K[b]]}, c)
        require(flux(act(n, t)) == v, "axion variation")
        changes.append(v)
    require(len(echelon(changes)) == expected, "axion rank")


def plus(a, b):
    return tuple(i+j for i, j in zip(a, b))


def neg(a):
    return tuple(-i for i in a)


def norm(a):
    return sum(i*i for i in a)


zero = (0, 0)
weights = list(product((-1, 0, 1), repeat=2))


def charge(q, l, r):
    return tuple(sum(a*b for a, b in zip((l[0], r[0], l[1], r[1]), row))
                 for row in zip(*q))


def momenta(q, l, r, reverse=False):
    left = charge(q, l, zero)
    right = charge(q, zero, r)
    return plus(left, neg(right) if reverse else right), plus(right, left)


def check_channels(q, reverse=False):
    # All possible sums of two one-particle labels, even if unsupported.
    for a, b in product(weights, repeat=2):
        for c, d in product(weights, repeat=2):
            l, r = plus(a, c), plus(b, d)
            p, h = momenta(q, l, r, reverse)
            require(p == h == plus(charge(q, a, b), charge(q, c, d)),
                    "signed internal momentum")


def spins(w):
    # twice the two SU(2) little group spins
    return {(0, 0): (1, 1), (1, 0): (1, 0),
            (0, 1): (0, 1), (1, 1): (0, 0)}[tuple(map(abs, w))]


def spectrum(q, swap=False):
    # First way: product of two gauge multiplets
    dc = Counter()
    for l, r in product(weights, repeat=2):
        a, b = spins(l)
        c, d = spins(r)
        if swap:
            c, d = d, c
        for u in range(abs(a-c), a+c+1, 2):
            for v in range(abs(b-d), b+d+1, 2):
                dc[charge(q, l, r), u, v] += 1
    # Second way: independent 6D multiplet character
    def spinor(a, b):
        return [a, neg(a), b, neg(b)]

    def vector(a, b):
        return [zero, plus(a, b), plus(a, neg(b)), plus(neg(a), b), neg(plus(a, b))]

    p, m = spinor(*q[:2]), spinor(*q[2:])
    x, y = vector(*q[:2]), vector(*q[2:])

    def pairsum(l, r):
        return [plus(u, v) for u in l for v in r]

    target = Counter()
    for charges, u, v in [([zero], 2, 2), (p, 2, 1), (m, 1, 2),
                          (x, 2, 0), (y, 0, 2), (pairsum(p, m), 1, 1),
                          (pairsum(x, m), 1, 0), (pairsum(p, y), 0, 1),
                          (pairsum(x, y), 0, 0)]:
        target.update((w, u, v) for w in charges)
    require(dc == target, "six-dimensional character")
    physical = Counter()
    for (w, u, v), n in dc.items():
        if w == zero:
            for i in range(-u, u+1, 2):
                for j in range(-v, v+1, 2):
                    physical[w, i+j] += n
        else:
            for i in range(abs(u-v), u+v+1, 2):
                physical[w, i] += n
    require(sum(n*(1 if w == zero else j+1) for (w, j), n in physical.items()) == 256,
            "state count")
    susy = physical[zero, 3]
    rs = 16 - pairsum(p, m).count(zero)
    rw = 10 - x.count(zero) - y.count(zero)
    require(susy == 2*q.count(zero), "supersymmetry count")
    require(physical[zero, 2] == 28 - rs - rw, "vector eating")
    require(physical[zero, 0] == 45 - 2*rs - rw + pairsum(x, y).count(zero),
            "massless scalars")
    rk = len(echelon([{i: z for i, z in enumerate(a) if z} for a in q]))
    return (rk, rs, rw, rw if rk == 2 else 0), (susy, physical[zero, 2], physical[zero, 0])


def scalar_test(q, omit_contact=False):
    a, b = (1, 1), (1, -1)
    left = [a, neg(a), b, neg(b)]
    right = [a, neg(a), neg(b), b]
    p = [(5, 1, 2, 0), (5, -1, -2, 0), (-5, 2, 0, 1), (-5, -2, 0, -1)]
    k = [x+charge(q, l, r) for x, l, r in zip(p, left, right)]

    def sq(x):
        return norm(x[1:])-x[0]**2

    require(all(sq(x) == 0 for x in k) and not any(map(sum, zip(*k))), "null uplift")
    s, t, u = [sq(plus(k[i], k[j])) for i, j in [(0, 1), (1, 2), (2, 0)]]
    require((s, t, u) == (-100, 46, 54), "massive invariants")

    def num(w):
        a, b, c = [int(w[i] == neg(w[j]) and w[l] == neg(w[3]))
                   for i, j, l in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]]
        f = 0 if omit_contact else 1
        return (a*(u-t)+f*s*(c-b), b*(s-u)+f*t*(a-c), c*(t-s)+f*u*(b-a))

    n, m = num(left), num(right)
    require(sum(n) == sum(m) == 0, "kinematic Jacobi")
    dc = sum(Q(i*j, d) for i, j, d in zip(n, m, [s, t, u]))
    klt = -s*(Q(n[0], s)-Q(n[1], t))*(Q(m[2], u)-Q(m[0], s))
    require(dc == klt == Q(2484, 25), "four-scalar double copy")
    return dc


def finite_color(q):
    # All conserving ordered four-letter words, in both factors.
    count = 0
    for p, r in (q[::2], q[1::2]):
        def node(w):
            return tuple(w[0]*x+w[1]*y for x, y in zip(p, r))
        grid = {node(w) for w in product(range(-4, 5), repeat=2)}
        for x, y, z in product(weights, repeat=3):
            last = neg(plus(plus(x, y), z))
            if last not in weights:
                continue
            labels = [node(w) for w in (x, y, z, last)]
            colors = []
            step = zero
            for j, u in enumerate(labels):
                require(step in grid, "finite grid")
                colors.append((step, j))
                step = plus(step, neg(u))
            require(step == zero, "color closure")
            edges = list(zip(colors, colors[1:]+colors[:1]))
            require([plus(i[0], neg(j[0])) for i, j in edges] == labels,
                    "color differences")
            hits = []
            for order in permutations([1, 2, 3]):
                seq = (0,)+order
                if all(edges[i][1] == edges[j][0] for i, j in zip(seq, seq[1:]+(0,))):
                    hits.append(order)
            require(hits == [(1, 2, 3)], "trace extraction")
            count += 1
    return count


def frame_check(g, lift):
    # On the only two relevant grades the trace-orthogonal projector
    # is the sum of outer products of root matrices divided by 12.
    pos = g[1]+g[2]
    for i, a in enumerate(pos):
        require(all(dot(a, b) == 12*int(i == j) for j, b in enumerate(pos)),
                "grade root normalization")
    rows = [{n: m.get((i, j), 0) for n, m in enumerate(g[0]) if (i, j) in m}
            for i, j in product(K, repeat=2)]
    so = [mix(v, g[0]) for v in kernel(rows, len(g[0]))]
    require(len(so) == 45, "Levi kernel")
    for m in so:
        for p, k in enumerate(K):
            pair = [{}, {}]
            pair[p] = m
            t = {(k, i, j): v for (i, j), v in m.items()}
            for a in pos:
                col = {i: v for (i, j), v in a.items() if j == k}
                for (i, x), v in m.items():
                    if i in col:
                        add(t, {(x, r, s): y for (r, s), y in a.items()}, -v*col[i])
            require(t == lift(pair), "frame flux projection")
    return so


def hessian_basis(so):
    sym = [add(dict(m), transpose(m)) for m in so]
    piv = echelon(sym)
    require(len(piv) == 25, "noncompact Levi dimension")
    return list(piv.values())


def hessian_check(tangents, pair, ranks_expected, physical):
    changes = [{(n, i, j): v for n, m in enumerate(pair)
                for (i, j), v in bracket(y, m).items()} for y in tangents]
    _, ds, dw, _ = ranks_expected
    rank = len(echelon(changes))+ds
    require(70-rank-ds-dw == physical[2], "physical Hessian nullity")


def fail_case(label, reason, test):
    try:
        test()
    except Rejected as err:
        if str(err) != reason:
            raise
        print("REJECT", label, "|", reason)
        return
    raise RuntimeError("mutation survived: "+label)


def main():
    g = generators()
    f2, f3, f4 = [filtered(g, d) for d in (2, 3, 4)]
    require([len(f2), len(f3), len(f4)] == [92, 16, 0], "filtered dimensions")
    require(len(echelon([flux(t) for t in f3])) == 16, "degree three coordinates")
    print("PASS 56 symplectic representation | 133 generators | filtered dimensions 92 16 0")
    gl = gl_basis()
    completion_check(g, f2, gl)
    print("PASS spin and tensor completions | all 92 basis elements")
    check_potential(f2, gl)
    for t in f3:
        require(not traceflip(t).keys() & t.keys(), "positive grade trace")
        for u in f2+f3:
            require(potential(t, u) == (dot(t, u) if u in f3 else 0),
                    "degree three potential")
    print("PASS polarized potential | all 5886 symmetric entries | rank 68 | nullity 40")
    lift = lift_builder(f2)
    tangents = hessian_basis(frame_check(g, lift))
    print("PASS frame projection | 90 twist directions")
    c = compact_cartan(g[2])
    words = 0
    for n, q in enumerate(examples):
        pair = twists(q, c)
        t = lift(pair)
        a, b = spectrum(q)
        require(potential(t, t) == 0 and ranks(t) == a, "gauge ranks")
        closed(t)
        local(t)
        shift_check(g, t, pair, a[1])
        hessian_check(tangents, pair, a, b)
        check_channels(q)
        words += finite_color(q)
        print("PASS case", n, "| gauge r,S,W,[S,S]", a, "| N,V0,scalars0", b,
              "| 256 states")
    print("PASS closure, locality, axion action, Hessian nullity, 39366 signed channel checks")
    print("PASS finite color trace extraction |", words, "ordered words")
    obstructed = f3[0]
    require(flux(obstructed) and potential(obstructed, obstructed) > 0,
            "pure flux obstruction")
    local(obstructed)
    closed(obstructed)
    print("PASS nonzero pure degree three sample | consistent | obstructed")
    print("PASS four massive external legs | BCJ = KLT =", scalar_test(q))
    fail_case("trace coefficient 7 to 6", "polarized potential",
              lambda: check_potential(f2, gl, 6))
    fail_case("noncommuting compact pair", "embedding equivariance",
              lambda: closed(lift([rotation(2, 3), rotation(3, 4)])))
    bad = add(dict(t), {(dual(K[0]), i, j): v for (i, j), v in pair[1].items()})
    fail_case("add magnetic charge", "mutual locality", lambda: local(bad))
    fail_case("remove tensor slots", "embedding equivariance",
              lambda: closed(tensor_slice(t, K+S)))
    fail_case("flip opposite momentum", "signed internal momentum",
              lambda: check_channels(q, True))
    fail_case("exchange right little spins", "six-dimensional character",
              lambda: spectrum(q, True))
    fail_case("omit scalar contact", "kinematic Jacobi", lambda: scalar_test(q, True))
    print("PASS 7 negative controls rejected | finite exact checks complete")


if __name__ == "__main__":
    main()
