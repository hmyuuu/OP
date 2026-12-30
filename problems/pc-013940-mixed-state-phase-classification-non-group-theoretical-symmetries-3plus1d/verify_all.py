"""Finite exact checks for PC-013940. No files, external packages or network."""
from collections import Counter, deque
from itertools import product


class Failure(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Failure(reason)


rejections = []


def reject(name, test, reason):
    try:
        test()
    except Failure as exc:
        require(str(exc) == reason, "mutation failed for an unintended reason")
        rejections.append(name)
    else:
        raise Failure("missed mutation " + name)


def tuples(n):
    return product(range(3), repeat=n)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b)) % 3


def plus(a, b):
    return tuple((x+y) % 3 for x, y in zip(a, b))


def neg(a):
    return tuple(-x % 3 for x in a)


def mul(k, v):
    return tuple(k*x % 3 for x in v)


def char_sum(hist):
    # Coefficients in the basis 1,zeta of Z[zeta].
    return hist[0]-hist[2], hist[1]-hist[2]


def fourier(q, h):
    require(char_sum(h) == (q, 0), "Fourier trace")


def moments(q, ds):
    # Coefficients of (t-1)^2 (t-q^2)^2 in increasing degree.
    b = q*q
    c = (b*b, -2*b*(1+b), 1+4*b+b*b, -2*(1+b), 1)
    require(len(ds) == 5 and sum(a*d for a, d in zip(c, ds)) == 0,
            "fourth moment")
    require(ds[0] == 1 and 4*(ds[1]-1) == b-1, "weights")


def bulk():
    for n in (1, 3, 5):
        q = 3**n
        h = Counter(2*dot(x, y) % 3 for x in tuples(n) for y in tuples(n))
        fourier(q, h)
        # m hyperbolic pairs are tensor products; square is inversion.
        ds = [1]
        for m in range(1, 5):
            total = q**(2*m) + 2*(char_sum(h)[0]**m // q**m) + 1
            require(total % 4 == 0, "projection not integral")
            ds.append(total//4)
        moments(q, ds)
        require((q-1) % 4 == 2, "orbit obstruction")
        if n == 3:
            require(ds[1] == 183, "rank-three d1")
            print("Bulk d[1..4] for q=27:", *ds[1:])
            reject("delete one Fourier character",
                   lambda: fourier(q, h-Counter({0: 1})), "Fourier trace")
            reject("increase fourth dimension",
                   lambda: moments(q, ds[:4]+[ds[4]+1]), "fourth moment")
    # All bicharacters on F_3^2, including nonsymmetric ones.
    counts = Counter()
    for a, b, c, d in tuples(4):
        mv = [(a*x+b*y, c*x+d*y) for x, y in tuples(2)]
        hist = Counter(dot(u, v) for u in tuples(2) for v in mv)
        rad = sum(not (x % 3 or y % 3) for x, y in mv)
        require(char_sum(hist) == (9*rad, 0), "handle trace")
        counts[9*rad] += 1
    require(counts == {9: 48, 27: 32, 81: 1}, "bicharacter histogram")
    print("Handle sums on F3^2: 48 x 9, 32 x 27, 1 x 81")


V = tuple(tuples(6))
ZERO = (0,)*6
BASE = (1, 1, 1, 0, 0, 0)


def J(v):
    return neg(v[3:]) + v[:3]


def omega(v, w):
    return (dot(v[:3], w[3:])-dot(w[:3], v[3:])) % 3


def line(v):
    return frozenset(plus(mul(i, v), mul(j, J(v))) for i, j in tuples(2))


def check_profiles(ls):
    generated = {line(v) for v in V if not omega(v, J(v))}
    require(set(ls) == generated, "incomplete profiles")
    for l in ls:
        require(all(J(v) in l and all(not omega(v, w) for w in l)
                    for v in l), "isotropy")


def phase(v, u):
    # (u.u)^-1 = u.u for nonzero elements of F3.
    a, b = v[:3], v[3:]
    pa = mul(dot(u, u)*dot(a, u), u)
    pb = mul(dot(u, u)*dot(b, u), u)
    return plus(a, neg(plus(pa, pb))) + plus(b, plus(pa, neg(pb)))


def search():
    # Search for words without using the pair-reduction proof.
    gates = [u for u in tuples(3) if dot(u, u) and next(i for i in u if i) == 1]
    words = {BASE: ()}
    todo = deque([BASE])
    while todo:
        v = todo.popleft()
        for u in gates:
            w = phase(v, u)
            if w not in words:
                words[w] = words[v]+(u,)
                todo.append(w)
    require(set(words) == {v for v in V if v != ZERO and not omega(v, J(v))},
            "word coverage")
    ls = sorted({line(v) for v in words}, key=min)
    ls.insert(0, line(ZERO))
    check_profiles(ls)
    reject("omit one nonzero profile", lambda: check_profiles(ls[:-1]),
           "incomplete profiles")
    return [(l, min((words[v] for v in l if v != ZERO), key=lambda w: (len(w), w))
             if len(l) > 1 else ()) for l in ls]


def orthogonal(l):
    return {v for v in V if all(omega(v, w) == 0 for w in l)}


def folded(l, perp, rel):
    require(len(rel) == 729 and {x for x, y in rel if y == ZERO} == l,
            "folding kernel")
    require({x for x, y in rel} == {y for x, y in rel} == perp,
            "folding projections")
    # Isotropy on a spanning set against every element, not random pairs.
    pivots = {}
    for x, y in sorted(rel):
        v = x+y
        for i, row in sorted(pivots.items()):
            v = plus(v, mul(-v[i], row))
        if any(v):
            i = next(j for j, a in enumerate(v) if a)
            pivots[i] = mul(v[i], v)
            require(all(omega(x, u) == omega(y, w) for u, w in rel),
                    "folding isotropy")
    require(len(pivots) == 6, "folded dimension")


def check_arrow(a, b):
    require(b <= a, "created a charge")


def charges(profiles):
    types = Counter()
    for i, (l, _) in enumerate(profiles):
        perp = orthogonal(l)
        require(orthogonal(perp) == l, "double orthogonal")
        require(len(l)*len(perp) == 729, "size of orthogonal")
        if i:
            # No further independent isotropic line can be appended.
            require(all(w in l or omega(w, J(w)) for w in perp), "larger space")
        n = {v[:3] for v in l}
        e = {v[3:] for v in l if v[:3] == ZERO[:3]}
        types[len(l), len(e), len(n)] += 1
        for sub, obs in [(n, {v[:3] for v in perp if v[3:] == ZERO[:3]}),
                         (e, {v[:3] for v in perp})]:
            require(obs == {a for a in tuples(3) if all(not dot(a,b) for b in sub)},
                    "one-form probe table")
        rel = {(plus(x, delta), x) for x in perp for delta in l}
        folded(l, perp, rel)
        if i == 1:
            reject("drop a gluing pair", lambda: folded(l, perp, rel-{(ZERO, ZERO)}),
                   "folding kernel")
    require(types == {(1, 1, 1): 1, (9, 3, 3): 4, (9, 1, 9): 24}, "profile counts")
    arrows = [(i, j) for i, (a, _) in enumerate(profiles)
              for j, (b, _) in enumerate(profiles) if b <= a]
    require(len(arrows) == 57 and all(i == j or j == 0 for i, j in arrows),
            "channel graph")
    reject("reverse a strict arrow", lambda: check_arrow(profiles[0][0],
           profiles[1][0]), "created a charge")
    print("Charge enumeration: 729 charges, 224 nonzero null vectors, 29 profiles")
    print("Types: 1 zero, 4 electric-intersecting, 24 transverse")
    print("Folding: 29 Lagrangian relations of size 729; 28 strict inclusions")

def cells(l):
    # Orbits under translations by L and duality on the allowed support.
    remaining = orthogonal(l)
    out = []
    while remaining:
        u = min(remaining)
        orbit = {u, J(u), neg(u), neg(J(u))}
        cell = {plus(x, y) for x in orbit for y in l}
        require(cell <= remaining, "orbit partition")
        out.append(cell)
        remaining -= cell
    return out


def sandwich(a, b, denominator):
    # Columns of the unnormalized basis are indicator functions of disjoint cells.
    # Inner products are intersection sizes. Calculate C_ab D_b^-1 C_ba
    # with denominators cleared, where D_b is the diagonal matrix of sizes.
    from math import prod
    d = prod(map(len, b))
    c = [[len(x & y) for y in b] for x in a]
    for i in range(len(a)):
        for j in range(len(a)):
            entry = sum(c[i][k]*c[j][k]*(d//len(y)) for k, y in enumerate(b))
            require(denominator*entry == (i == j)*len(a[i])*d,
                    "sandwich factor")


def bulk_projections(profiles):
    blocks = [cells(l) for l, _ in profiles]
    require(len(blocks[0]) == 183 and all(len(b) == 3 for b in blocks[1:]),
            "gauged ranks")
    for i, a in enumerate(blocks[1:], 1):
        for j, b in enumerate(blocks):
            sandwich(a, b, 1 if i == j or j == 0 else 81)
    reject("replace bulk overlap by 1/9",
           lambda: sandwich(blocks[1], blocks[2], 9), "sandwich factor")
    print("Gauged bulk: 183 dimensions, 28 rank-three projections, 756 ordered overlaps 1/81")


# Exact ternary linear algebra. Two disjoint bit masks mark entries 1 and 2.
Z = (0, 0)


def flip(x):
    return x[1], x[0]


def add(x, y):
    a, b = x
    c, d = y
    return ((a & ~(c | d)) | (c & ~(a | b)) | (b & d),
            (b & ~(c | d)) | (d & ~(a | b)) | (a & c))


def scale(j, x):
    return (Z, x, flip(x))[j % 3]


def inner(x, y):
    a, b = x
    c, d = y
    return (((a & c) | (b & d)).bit_count()-((a & d) | (b & c)).bit_count()) % 3


def shift(x, n):
    return x[0] << n, x[1] << n


def unit(j):
    return 1 << j, 0


def bits(a):
    while a:
        lo = a & -a
        yield lo.bit_length()-1
        a ^= lo


def image(cols, x):
    y = Z
    for j in bits(x[0]):
        y = add(y, cols[j])
    for j in bits(x[1]):
        y = add(y, flip(cols[j]))
    return y


def rank(rows, mask=-1):
    pivots = {}
    for a, b in rows:
        a &= mask
        b &= mask
        while a | b:
            p = (a | b).bit_length()-1
            if b >> p:
                a, b = b, a
            if p not in pivots:
                pivots[p] = a, b
                break
            a, b = add((a, b), flip(pivots[p]))
    return len(pivots)


def pack(parts, width):
    r = Z
    for j, x in enumerate(parts):
        r = add(r, shift(x, j*width))
    return r


def bit_tests():
    def encode(v):
        return (sum(1 << j for j, x in enumerate(v) if x == 1),
                sum(1 << j for j, x in enumerate(v) if x == 2))
    for a in tuples(3):
        for b in tuples(3):
            require(add(encode(a), encode(b)) == encode(plus(a, b))
                    and inner(encode(a), encode(b)) == dot(a, b), "bit arithmetic")


class Cube:
    def __init__(self, s):
        self.s = s
        self.xyz = list(product(range(s), repeat=3))
        self.edges = [(pos, i) for pos in self.xyz for i in range(3)]
        self.num = {key: j for j, key in enumerate(self.edges)}
        self.e = len(self.edges)
        self.d = 2*s**3-2
        self.K, self.t = [], []
        for pos, i in self.edges:
            j, k = (i+1) % 3, (i+2) % 3
            p = self.step(pos, i)
            a = add(self.link(self.step(p, j), k), flip(self.link(p, k)))
            b = add(self.link(self.step(p, k), j), flip(self.link(p, j)))
            self.K.append(add(a, flip(b)))
            self.t.append(self.link(tuple((a+1) % s for a in pos), i))
        # Closed cochains: gradients and the three sheets of wrapped edges.
        self.closed = []
        for p in self.xyz:
            c = Z
            for i in range(3):
                c = add(c, add(self.link(self.step(p, i, -1), i), flip(self.link(p, i))))
            self.closed.append(c)
        for i in range(3):
            self.closed.append((sum(1 << j for j, (p, k) in enumerate(self.edges)
                                    if k == i and p[i] == 0), 0))
        require(rank(self.K) == self.d and rank(self.closed) == self.e-self.d,
                "curl rank")
        require(all(image(self.K, g) == Z for g in self.closed), "closed shifts")
        for j in range(self.e):
            # t K^T = K; assemble the transpose column from the actual rows.
            kt = (sum(1 << h for h, (a, b) in enumerate(self.K) if (a >> j) & 1),
                  sum(1 << h for h, (a, b) in enumerate(self.K) if (b >> j) & 1))
            require(image(self.t, kt) == self.K[j], "curl transpose")

    def step(self, pos, i, off=1):
        p = list(pos)
        p[i] = (p[i]+off) % self.s
        return tuple(p)

    def link(self, p, i):
        return unit(self.num[p, i])

    def Q(self, v, translate=True):
        return tuple(flip(image(self.t, y) if translate else y) for y in v[3:])+v[:3]

    def lift(self, v, word):
        for u in word:
            # v <- v + u (u^T u)^(-1) u^T (Qv-v)
            diff = [add(x, flip(y)) for x, y in zip(self.Q(v), v)]
            a = b = Z
            for j in range(3):
                a = add(a, scale(u[j], diff[j]))
                b = add(b, scale(u[j], diff[j+3]))
            v = tuple(add(x, scale(dot(u, u)*c, d))
                      for x, c, d in zip(v, u+u, [a]*3+[b]*3))
        return v

    def physical(self, v):
        return pack(v[:3], self.e), pack([image(self.K, y) for y in v[3:]], self.e)

    def commutators(self, translate=True):
        # Test all pairs of scalar-sector generators, including the sign of Q.
        basis = [(unit(j), Z, Z, Z, Z, Z) for j in range(self.e)]
        b = basis+[self.Q(v) for v in basis]
        a = [self.physical(v) for v in b]
        c = [self.physical(self.Q(v, translate)) for v in b]
        require(all(symp(a[i], a[j]) == symp(c[i], c[j])
                    for i in range(len(a)) for j in range(i)), "Q pairing")

    def rows(self, word, colors, close=True):
        # Generate physical stabilizers or the subspace used for twirling.
        rows = []
        if close:
            rows.extend((shift(c, j*self.e), Z) for j in range(3) for c in self.closed)
        for a in colors:
            for i in range(self.e):
                v = tuple(scale(j, unit(i)) for j in a)+(Z,)*3
                for g in (v, self.Q(v)):
                    w = self.lift(g, word)
                    require(self.Q(w) == self.lift(self.Q(g), word), "Q equivariance")
                    rows.append(self.physical(w))
        return rows

    def join(self, rows):
        return [add(x, shift(y, 3*self.e)) for x, y in rows]

    def test_profiles(self, profiles):
        # Test on the full tensor Pauli space, including the closed shifts.
        closed = 3*(self.e-self.d)
        for l, word in profiles:
            active = len(l) > 1
            colors = [(1, 1, 1)] if active else []
            checks = self.rows(word, colors)
            other = [(1, 2, 0), (0, 1, 2)] if active else [(1,0,0),(0,1,0),(0,0,1)]
            residual = self.rows(word, other)
            require(rank(self.join(checks)) == closed + (2*self.d if active else 0),
                    "stabilizer rank")
            require(all(not symp(u, v) for u in checks for v in checks),
                    "noncommuting checks")
            require(all(not symp(u, v) for u in checks for v in residual),
                    "centralizer inclusion")
            require(rank(self.join(residual)) + rank(self.join(checks)) == 6*self.e,
                    "centralizer dimension")
            if active:
                v = BASE
                for u in word:
                    v = phase(v, u)
                require(line(v) == l, "wrong lifted line")
                # Verify the actual centralizer of the downward twirl by rank.
                twirl = self.rows((), [(1,0,0),(0,1,0),(0,0,1)], close=False)
                pair_rows = [(sum(1 << j for j, w in enumerate(twirl) if symp(x,w) == 1),
                              sum(1 << j for j, w in enumerate(twirl) if symp(x,w) == 2))
                             for x in checks]
                require(rank(pair_rows) == 2*self.d, "twirl leaves extra checks")

    def entropy_test(self):
        # One mixed non-real lift. I,O are two opposite cubes of outgoing edges.
        stabilizers = self.join(self.rows(((1, 0, 0),), [(1, 1, 1)]))
        def box(lo):
            base = sum(1 << j for j, (p, i) in enumerate(self.edges)
                       if all(lo <= x < lo+2 for x in p))
            return sum(base << (j*self.e) for j in range(6))
        a, c = box(0), box(self.s//2)
        def sub(mask):
            return rank(stabilizers, mask)
        cmi = sub(a)+sub(c)-sub(a|c)
        mi = sub(~a)+sub(~c)-sub(~(a|c))-sub(-1)
        require(mi == cmi == 0, "shield and clustering")
        print("8^3 lattice: MI and CMI for separated boxes (log_3 units):", mi, cmi)


def symp(a, b):
    return (inner(a[0], b[1])-inner(b[0], a[1])) % 3


# Large disks use sparse integer coordinates, away from periodic seams.
def move(p, delta):
    return tuple(a+b for a, b in zip(p, delta))


def axis(i):
    return tuple(int(i == j) for j in range(3))


def curl(f):
    z = Counter()
    for p, i in f:
        j, k = (i+1) % 3, (i+2) % 3
        x = move(p, axis(i))
        z[move(x, axis(j)), k] += 1
        z[x, k] -= 1
        z[move(x, axis(k)), j] -= 1
        z[x, j] += 1
    return {k: v for k, v in z.items() if v}


def translate(f, j):
    return {(move(p, (j,)*3), k) for p, k in f}


def link_test(f, g):
    a, b = curl(f), curl(g)
    require(sum(b.get(k, 0) for k in f) == sum(a.get(k, 0) for k in g) == -1,
            "linked pairing")


def disks():
    r = 16
    rg = range(-r, r+1)
    f = {((0, y, z), 0) for y in rg for z in rg}
    g = {((x, 0, z+r), 1) for x in rg for z in rg}
    a, b = curl(f), curl(g)
    require(len(a) == len(b) == 4*(2*r+1), "perimeter")
    sep = min(max(abs(x-y) for x, y in zip(p, q)) for p, i in a for q, j in b)
    require(sep >= r-1, "rim separation")
    for j in range(-4, 5):
        link_test(f, translate(g, j))
    reject("move second disk off the link",
           lambda: link_test(f, translate(g, 3*r)), "linked pairing")
    # t f - f = gradient + rim, constructing the potential explicitly.
    # Shift the normal component first, then move the other directions.
    pot = {(1, y, z) for y in rg for z in rg}
    diff = Counter(translate(f, 1))
    diff.subtract(f)
    for p in pot:
        for i in range(3):
            diff[p, i] -= 1
            diff[move(p, neg_unit(i)), i] += 1
    changes = [p for (p, i), v in diff.items() if v % 3]
    require(changes and all(any(max(abs(x-y) for x, y in zip(p, q)) <= 2
                                for q, i in a) for p in changes), "rim cleaning")
    print("Linked squares: side 33, rim separation", sep, "and both pairings -1")


def neg_unit(i):
    return tuple(-a for a in axis(i))


def main():
    bulk()
    profiles = search()
    charges(profiles)
    bulk_projections(profiles)
    bit_tests()
    c = Cube(2)
    c.commutators()
    reject("erase translation in gauging", lambda: c.commutators(False), "Q pairing")
    c.test_profiles(profiles)
    print("2^3 lattice: all 29 stabilizer ranks, commutants, Q actions and strict twirls")
    Cube(3).commutators()
    Cube(8).entropy_test()
    disks()
    for name in rejections:
        print("REJECTED:", name)
    require(len(rejections) >= 5, "too few controls")
    print("PASS: exact finite checks and", len(rejections), "negative controls")


if __name__ == "__main__":
    main()
