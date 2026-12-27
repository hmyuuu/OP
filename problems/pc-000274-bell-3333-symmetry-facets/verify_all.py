"""PC-274. Exact, single-threaded census for the scope stated in proof.md.
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

No files, external packages, network, precomputed lists or random choices are used.
The last 147 lines before PASS give full homogeneous coefficient matrices.
"""

from array import array
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd

if not __debug__:
    raise SystemExit("Run without -O. The assertions are part of the certificate.")

# A point of one party's degree-nine permutation representation is 3*x+a.
# W sends each setting block to a block. M[i][j] applies j first.
R = range(3)
P = list(permutations(R))
D = list(product(R, repeat=3))
IDS = range(1296)
W = [
    tuple(3 * p[x] + q[x][a] for x in R for a in R)
    for p in P
    for q in product(P, repeat=3)
]
iw = {w: i for i, w in enumerate(W)}


def mulrow(w):
    return array("H", (iw[tuple(map(w.__getitem__, u))] for u in W))


M = [mulrow(w) for w in W]
inv = [m.index(0) for m in M]


def conj(i, j):
    return M[M[i][j]][inv[i]]


def powers(i):
    t = [0]
    while x := M[t[-1]][i]:
        t.append(x)
    return tuple(t)


ordw = [len(powers(i)) for i in IDS]


def label(i):
    """Cycle of settings, decorated by order of outcome twist. S=2, T=3."""
    v = W[i]
    d = []
    for a in R:
        s = v[3 * a] // 3
        t = 1
        while s != a and s > a:
            s = v[3 * s] // 3
            t += 1
        if s < a:
            continue
        q = powers(i)[t % ordw[i]]
        perm = tuple(x % 3 for x in W[q][3 * a : 3 * a + 3])
        o = 1 if perm == P[0] else (2 if any(perm[b] == b for b in R) else 3)
        d.append(("", "", "S", "T")[t] + str(o))
    return "".join(sorted(d))


L = [label(i) for i in IDS]


@lru_cache(None)
def normalizer(H):
    return tuple(i for i in IDS if all(conj(i, j) in H for j in H))


def subgroups():
    # Representatives by W-conjugacy. The 12 line only needs A4.
    # Attach a normalizing element of prime order modulo H.
    G = {1: [(0,)]}
    for n, p in [(2, 2), (3, 3), (4, 2), (6, 2), (8, 2), (9, 3), (12, 3)]:
        seen = set()
        G[n] = []
        for H in G[n // p]:
            if n == 12 and any(ordw[i] == 4 for i in H):
                continue
            for i in normalizer(H):
                if i in H or powers(i)[p % ordw[i]] not in H:
                    continue
                K = tuple(sorted(M[a][b] for a in powers(i)[:p] for b in H))
                if K in seen:
                    continue
                if n == 12 and any(ordw[t] == 6 for t in K):
                    continue
                G[n].append(K)
                seen.update(tuple(sorted(conj(j, k) for k in K)) for j in IDS)
    return G


def generate(H):
    B = [0]
    gen = []
    for i in H:
        if i in B:
            continue
        gen.append(i)
        for j in B:
            for k in gen:
                if M[j][k] not in B:
                    B.append(M[j][k])
    assert len(B) == len(H)
    return gen


def isos(H, K):
    gen = generate(H)
    for imgs in product(*([j for j in K if ordw[i] == ordw[j]] for i in gen)):
        B = [0]
        f = {0: 0}
        for j in B:
            for i, k in zip(gen, imgs):
                u = M[j][i]
                v = M[f[j]][k]
                if u not in f:
                    f[u] = v
                    B.append(u)
        if len(set(f.values())) == len(H) and all(
            f[M[j][i]] == M[f[j]][k] for j in H for i, k in zip(gen, imgs)
        ):
            yield f


@lru_cache(None)
def induced(H):
    return sorted({tuple(conj(i, h) for h in H) for i in normalizer(H)})


def graphs(H, K, swap):
    # Graph subgroup (h,f(h)), with optional extra generator (a,b) -> (b,t*a).
    # For the preserving case use the two independent normalizer actions.
    seen = set()
    for f in isos(H, K):
        if swap:
            for t in H:
                if f[t] == t and all(f[f[i]] == conj(t, i) for i in H):
                    yield f, t
        else:
            if tuple(f[i] for i in H) in seen:
                continue
            yield f, None
            for y in induced(K):
                g = dict(zip(K, y))
                for x in induced(H):
                    seen.add(tuple(g[f[i]] for i in x))


def pairs(G):
    for swap in (False, True):
        for n in (3, 4) if swap else (6, 8, 9, 12):
            for i, H in enumerate(G[n]):
                for K in [H] if swap else G[n][i:]:
                    for f, t in graphs(H, K, swap):
                        yield H, K, f, t


def permute(x, w):
    a = [0] * 3
    for i in R:
        s, t = divmod(w[3 * i + x[i]], 3)
        a[s] = t
    return tuple(a)


V = [tuple(D.index(permute(x, w)) for x in D) for w in W]
X = list(product(D, repeat=2))
events = [tuple((3 * i + a[i]) * 9 + 3 * j + b[j] for i in R for j in R) for a, b in X]


def orbit_rows(H, K, f, t):
    # Four bits per count suffice since exactly nine events occur on each vertex.
    # Equal packed rows are exactly equal event orbit counts.
    # build event orbits under graph generators
    gen = [(W[i], W[f[i]], False) for i in generate(H)]
    if t is not None:
        gen.append((W[0], W[t], True))
    c = [-1] * 81
    n = 0
    for z in range(81):
        if c[z] >= 0:
            continue
        c[z] = n
        b = [z]
        for k in b:
            i, j = divmod(k, 9)
            for a, d, r in gen:
                y = a[j] * 9 + d[i] if r else a[i] * 9 + d[j]
                if c[y] == -1:
                    c[y] = n
                    b.append(y)
        n += 1
    add = [1 << (4 * k) for k in c]
    rows = tuple(sum(map(add.__getitem__, e)) for e in events)
    return rows, n


def essential(vals):
    for d in (1, 3, 9, 27, 81, 243):
        for a, b in combinations(R, 2):
            if not any(
                vals[i + d * a] != vals[i + d * b]
                for base in range(0, 729, d * 3)
                for i in range(base, base + d)
            ):
                return False
    return True


def echelon(rows):
    """Row basis by integer elimination and gcd reduction, no modular test."""
    piv = {}
    for row in rows:
        for i, r in piv.items():
            if row[i]:
                a, b = r[i], row[i]
                row = [a * x - b * y for x, y in zip(row, r)]
                m = gcd(*row)
                if m > 1:
                    row = [x // m for x in row]
        for i, z in enumerate(row):
            if z:
                piv[i] = row
                break
    return piv


def unpack(x, n):
    return tuple((x >> (4 * i)) & 15 for i in range(n))


def pure(i):
    return all(W[i][3 * x] // 3 == x for x in R)


def moved(i):
    return [x for x in R if any(W[i][3 * x + a] != 3 * x + a for a in R)]


def odd(i, x, a):
    b = W[i][3 * x + a] % 3
    return (a < b) - (a > b)


@lru_cache(None)
def check_split(i, j):
    """Check the splitting identities on a spanning set of invariant forms."""
    h = tuple(sorted(powers(i)))
    k = tuple(sorted(powers(j)))
    f = dict(zip(powers(i), powers(j)))
    vals, n = orbit_rows(h, k, f, None)
    m, u = moved(i), moved(j)
    assert pure(i) and pure(j) and ordw[i] == ordw[j] and m and u
    if ordw[i] == 3:
        # Every orbit sum separates into its moved and stationary parts.
        assert len(m) < 3
        for z, (a, b) in enumerate(X):
            on = tuple(q if x in m else 0 for x, q in enumerate(a)) + tuple(
                q if y in u else 0 for y, q in enumerate(b)
            )
            off = tuple(q if x not in m else 0 for x, q in enumerate(a)) + tuple(
                q if y not in u else 0 for y, q in enumerate(b)
            )

            def at(r):
                return vals[27 * D.index(r[:3]) + D.index(r[3:])]

            assert tuple(
                x + y for x, y in zip(unpack(vals[z], n), unpack(vals[0], n))
            ) == tuple(x + y for x, y in zip(unpack(at(on), n), unpack(at(off), n)))
    else:
        assert ordw[i] == 2 and len(m) == 1
        # The odd component of each orbit sum lies in the stated star span.
        # Work with twice the odd part, i.e. the difference under Alice's flip.
        x = m[0]
        basis = [tuple(odd(i, x, a[x]) * odd(j, y, b[y]) for a, b in X) for y in u]
        idx = tuple(V[i][a] * 27 + b for a in range(27) for b in range(27))
        cols = zip(*(unpack(k, n) for k in vals))
        differences = [tuple(c[z] - c[idx[z]] for z in range(729)) for c in cols]
        assert len(echelon(basis + differences)) == len(basis)
        for y in u:
            for sign in (-1, 1):
                pos = [
                    (a, b)
                    for a, b in product(R, repeat=2)
                    if odd(i, x, a) * odd(j, y, b) == sign
                ]
                assert len(pos) == 2
                for a, b in product(R, repeat=2):
                    q = odd(i, x, a) * odd(j, y, b)
                    assert abs(q) + sign * q == 2 * int((a, b) in pos)
    return True


def skip(f):
    for i, j in list(f.items()) + [(b, a) for a, b in f.items()]:
        if (
            pure(i)
            and pure(j)
            and (
                (ordw[i] == 2 and len(moved(i)) == 1)
                or (ordw[i] == 3 and len(moved(i)) < 3)
            )
        ):
            assert check_split(i, j)
            return True
    return False


TYPES = [(6, False), (8, False), (9, False), (12, False), (3, True), (4, True)]


def partitions(G):
    C = {}
    counts = {k: [0] * 4 for k in TYPES}
    for H, K, f, t in pairs(G):
        assert set(f) == set(H) and set(f.values()) == set(K)
        assert all(f[M[a][b]] == M[f[a]][f[b]] for a in H for b in H)
        q = counts[len(H), t is not None]
        q[0] += 1
        if skip(f):
            continue
        q[1] += 1
        rows, d = orbit_rows(H, K, f, t)
        if not essential(rows):
            continue
        q[2] += 1
        if rows not in C:
            C[rows] = (d, H, K, f, t)
            q[3] += 1
        else:
            assert C[rows][0] == d
    assert list(counts.values()) == [
        [114, 33, 29, 29],
        [91, 29, 13, 12],
        [31, 5, 5, 5],
        [1, 1, 1, 1],
        [16, 8, 8, 8],
        [82, 56, 49, 46],
    ]
    print(
        "local order, exchange, graphs, after splitting, after outcome test, fresh projections"
    )
    for k in TYPES:
        print(*k, *counts[k])
    return C


def primitive(v):
    g = gcd(*v)
    return v if g <= 1 else tuple(x // g for x in v)


def initial(rows):
    # solve for column vectors giving unit positions on greedy row basis
    cols = [tuple(v) for v in zip(*rows)]
    keep = []
    basis = []
    for i in range(len(rows)):
        j = next((k for k, c in enumerate(cols) if c[i]), None)
        if j is None:
            continue
        p = cols.pop(j)
        if p[i] < 0:
            p = tuple(-x for x in p)

        def reducecol(c, i=i, p=p):
            if not c[i]:
                return c
            a, b = p[i], c[i]
            return primitive(tuple(a * x - b * y for x, y in zip(c, p)))

        cols = [reducecol(c) for c in cols]
        keep = [reducecol(c) for c in keep] + [primitive(p)]
        basis.append(i)
    return keep, basis


def dd(rows):
    """Intersect the nonnegative orthant with the column space.
    Each ray is stored by all its slacks, even at future cuts.
    tight[k] encodes the old active inequalities of ray k.
    """
    rays, basis = initial(rows)
    d = len(basis)
    mask = sum(1 << i for i in basis)
    todo = [i for i in range(len(rows)) if not (mask >> i) & 1]
    tight = [mask ^ (1 << i) for i in basis]
    while todo:
        i = todo.pop(0)
        pos = [k for k, v in enumerate(rays) if v[i] > 0]
        neg = [k for k, v in enumerate(rays) if v[i] < 0]
        new = 1 << i
        if neg:
            incidence = [0] * len(rows)
            for k, t in enumerate(tight):
                b = 1 << k
                while t:
                    u = t & -t
                    incidence[u.bit_length() - 1] |= b
                    t ^= u
            nr = [v for v in rays if v[i] >= 0]
            nt = [t if v[i] > 0 else t | new for t, v in zip(tight, rays) if v[i] >= 0]
            positive = sum(1 << j for j in pos)
            for k in neg:
                c = tight[k]
                w = rays[k]
                candidates = (
                    pos
                    if len(pos) < 500
                    else large_common(c, incidence, d - 2, positive)
                )
                for j in candidates:
                    ab = c & tight[j]
                    if ab.bit_count() < d - 2:
                        continue
                    # A third old ray on their common face rules out adjacency.
                    x = ab
                    others = ~((1 << j) | (1 << k))
                    while x and others:
                        u = x & -x
                        others &= incidence[u.bit_length() - 1]
                        x ^= u
                    if not others:
                        a, b = rays[j][i], -w[i]
                        nr.append(
                            primitive(tuple(a * z + b * y for z, y in zip(w, rays[j])))
                        )
                        nt.append(ab | new)
            rays, tight = nr, nt
        else:
            tight = [t if v[i] > 0 else t | new for t, v in zip(tight, rays)]
    assert all(min(v) >= 0 and gcd(*v) == 1 for v in rays)
    return d - 1, rays


def large_common(c, incidence, m, positive):
    # Pointwise binary count, all old rays at once, implemented by bit sets.
    acc = []
    while c:
        u = c & -c
        carry = incidence[u.bit_length() - 1]
        c ^= u
        for i, a in enumerate(acc):
            acc[i], carry = a ^ carry, a & carry
            if not carry:
                break
        if carry:
            acc.append(carry)
    if m.bit_length() > len(acc):
        return
    result = positive
    for a in acc:
        result = (result & a) if m & 1 else (result | a)
        m >>= 1
    result &= positive
    while result:
        u = result & -result
        yield u.bit_length() - 1
        result ^= u


# Deterministic vertices in homogeneous contrast coordinates.
loc = [(1,) + tuple(int(a[x] == z) for x in R for z in range(2)) for a in D]
full = [tuple(i * j for i in a for j in b) for a in loc for b in loc]


def extract(v):
    # Coefficients in the indicator basis, outcome 2 omitted.
    Q = [26] + [26 - (2 - z) * d for d in (9, 3, 1) for z in range(2)]
    return tuple(
        v[27 * x + y]
        - (v[27 * x + 26] if j else 0)
        - (v[27 * 26 + y] if i else 0)
        + (v[-1] if i * j else 0)
        for i, x in enumerate(Q)
        for j, y in enumerate(Q)
    )


def induced_perms(H, K, f, t, ix):
    # Only a subset of the normalizer is needed. Each maps projected rows to rows.
    cl = [i for i in normalizer(H) if all(conj(i, h) == h for h in H)]
    cr = [i for i in normalizer(K) if all(conj(i, h) == h for h in K)]
    if t is None:
        pairs = [(i, 0) for i in cl] + [(0, j) for j in cr]
    else:
        pairs = [(i, i) for i in cl]
    idp = tuple(range(max(ix) + 1))
    group = {idp}
    gen = []
    for i, j in pairs:
        a = [-1] * len(idp)
        for k, h in enumerate(ix):
            z = ix[V[i][k // 27] * 27 + V[j][k % 27]]
            assert a[h] in (-1, z)
            a[h] = z
        s = tuple(a)
        assert sorted(s) == list(idp)
        if s not in group:
            gen.append(s)
            b = list(group)
            for p in b:
                for q in gen:
                    u = tuple(map(p.__getitem__, q))
                    if u not in group:
                        group.add(u)
                        b.append(u)
    return gen


def orbit(v, gen):
    members = [v]
    seen = {v}
    for x in members:
        for g in gen:
            u = tuple(map(x.__getitem__, g))
            if u not in seen:
                seen.add(u)
                members.append(u)
    return seen


def fullrank(v):
    return len(echelon(full[i] for i, x in enumerate(v) if not x))


def scan(rows, n, H, K, f, t):
    x = sorted(set(rows))
    r = [unpack(k, n) for k in x]
    d, rays = dd(r)
    index = {k: i for i, k in enumerate(x)}
    ix = tuple(index[k] for k in rows)
    gen = induced_perms(H, K, f, t, ix)
    todo = set(rays)
    assert len(todo) == len(rays)
    # Every projected vertex assignment is present, including all its preimages.
    kept = []
    hist = Counter()
    for v in rays:
        if v not in todo:
            continue
        orb = orbit(v, gen)
        assert orb <= todo
        todo -= orb
        u = tuple(map(v.__getitem__, ix))
        assert min(u) == 0 and gcd(*v) == 1
        assert values(extract(u)) == u
        assert len(echelon(row for j, row in enumerate(r) if v[j] == 0)) == d
        if not essential(u):
            hist[-1] += len(orb)
            continue
        if u.count(0) < 48:
            hist[0] += len(orb)
            continue
        k = fullrank(u)
        assert k <= 48
        hist[k] += len(orb)
        if k == 48:
            kept.append(u)
    assert not todo
    assert sum(hist.values()) == len(rays)
    return d, len(rays), hist, kept


def triple(v):
    return (v[:3], v[3:6], v[6:])


def sig(row):
    return tuple(sorted(tuple(sorted(block)) for block in triple(row)))


def orders(m):
    # lex sort row signatures within settings and the resulting triples
    rowkeys = [sig(row) for row in m]
    rp = []
    for block in triple(tuple(range(9))):
        target = sorted(rowkeys[i] for i in block)
        rp.append(
            (
                target,
                [p for p in permutations(block) if [rowkeys[i] for i in p] == target],
            )
        )
    target = sorted(s for s, q in rp)
    for pi in P:
        if [rp[i][0] for i in pi] == target:
            for a, b, c in product(*(rp[i][1] for i in pi)):
                yield a + b + c


def matrix(v):
    # sum over conditional deterministic events
    m = [0] * 81
    for x, e in zip(v, events):
        if x:
            for i in e:
                m[i] += x
    return tuple(tuple(m[i : i + 9]) for i in range(0, 81, 9))


def canonical(v):
    """Use row signatures to restrict the row orders. For each, sorting
    columns within blocks, then blocks, solves the other party exactly.
    """
    m = matrix(v)
    ans = None
    count = 0
    for a in [m, tuple(zip(*m))]:
        for p in orders(a):
            cols = tuple(zip(*(a[i] for i in p)))
            blocks = tuple(tuple(sorted(b)) for b in triple(cols))
            key = tuple(sorted(blocks))
            assert (
                all(len(set(block)) == 3 for block in blocks) and len(set(blocks)) == 3
            )
            if ans is None or key < ans:
                ans, count = key, 1
            elif key == ans:
                count += 1
    return ans, count


def stabilizer(v):
    # Test all row reorderings and both party orders. Matching distinct blocks
    # and then their columns forces a unique column permutation, or fails.
    m = matrix(v)
    target = tuple(zip(*m))
    dest = tuple(frozenset(b) for b in triple(target))
    assert len(set(dest)) == 3 and all(len(x) == 3 for x in dest)
    out = []
    for exchanged, B in enumerate((m, tuple(zip(*m)))):
        for i, w in enumerate(W):
            cols = triple(tuple(zip(*(B[r] for r in w))))
            positions = {frozenset(block): k for k, block in enumerate(cols)}
            if not all(b in positions for b in dest):
                continue
            u = [positions[b] for b in dest]
            q = iw[
                tuple(
                    3 * k + cols[k].index(y)
                    for k, block in zip(u, triple(target))
                    for y in block
                )
            ]
            assert all(
                v[27 * a + b]
                == v[
                    (27 * V[q][b] + V[i][a]) if exchanged else (27 * V[i][a] + V[q][b])
                ]
                for a in range(27)
                for b in range(27)
            )
            out.append((i, q, exchanged))
    return out


nzcols = [tuple(j for j, x in enumerate(row) if x) for row in full]


def values(c):
    return tuple(sum(map(c.__getitem__, ix)) for ix in nzcols)


def marginal_info(v):
    return sum(
        len({sum(row) for row in b}) > 1
        for m in [matrix(v), tuple(zip(*matrix(v)))]
        for b in triple(m)
    )


def model_checks():
    assert len(X) == len(set(events)) == 729 and len(full[0]) == 49
    assert len(echelon(full)) == 49
    assert len(echelon(tuple(int(i in e) for i in range(81)) for e in events)) == 49

    # Full table equalities, with normalization homogenized.
    def equation(indices, minus=(), constant=0):
        return (constant,) + tuple(
            int(i in indices) - int(i in minus) for i in range(81)
        )

    def cell(x, y, a, b):
        return (3 * x + a) * 9 + 3 * y + b

    eq = [
        equation([cell(x, y, a, b) for a, b in product(R, repeat=2)], constant=-1)
        for x, y in product(R, repeat=2)
    ]
    for x, a, y in product(R, R, (1, 2)):
        eq.append(
            equation([cell(x, y, a, b) for b in R], [cell(x, 0, a, b) for b in R])
        )
        eq.append(
            equation([cell(y, x, b, a) for b in R], [cell(0, x, b, a) for b in R])
        )
    assert len(echelon(eq)) == 33 and 81 - 33 == 48
    assert all(c[0] + sum(c[i + 1] for i in e) == 0 for c in eq for e in events)
    assert all(values(extract(u)) == u for u in zip(*full))
    assert len(iw) == len(W) == 6**4 and 2 * len(W) ** 2 == 3359232
    assert all(sorted(w) == list(range(9)) for w in W)
    assert all(sorted(v) == list(range(27)) for v in V)
    # Centered outcome indicators and their transport for the one-party lemma.
    contrasts = [
        tuple(3 * int(a[x] == b) - 1 for a in D) for x, b in product(R, repeat=2)
    ]
    assert len(echelon(contrasts)) == 6
    for i, w in enumerate(W):
        assert all(
            contrasts[w[k]][V[i][r]] == contrasts[k][r]
            for r in range(27)
            for k in range(9)
        )
        if i and not pure(i):
            x = next(x for x in R if w[3 * x] // 3 != x)
            y = w[3 * x] // 3
            assert {(a[x], a[y]) for a in D} == set(product(R, repeat=2))
            assert {w[k] // 3 for k in range(3 * x, 3 * x + 3)} == {y}
        elif i:
            assert moved(i)
    assert L.count("333") == 8
    shift = L.index("333")
    assert {conj(i, shift) for i in IDS} == {i for i in IDS if L[i] == "333"}
    print(
        "729 deterministic tables, equality rank 33, affine dimension 48, group order 3359232"
    )


def group_checks(G):
    # Index extensions have the claimed orders and are subgroups.
    sizes = []
    for n, reps in G.items():
        count = 0
        seen = set()
        for h in reps:
            assert len(h) == len(set(h)) == n and h[0] == 0
            assert all(M[i][j] in h for i in h for j in h)
            conjugates = {tuple(sorted(conj(i, j) for j in h)) for i in IDS}
            assert not seen.intersection(conjugates)
            seen.update(conjugates)
            assert len(conjugates) * len(normalizer(h)) == 1296
            count += len(conjugates)
        sizes.append((n, len(reps), count))
    assert sizes == [
        (1, 1, 1),
        (2, 5, 135),
        (3, 4, 49),
        (4, 9, 567),
        (6, 20, 675),
        (8, 7, 459),
        (9, 5, 49),
        (12, 1, 27),
    ]
    print(
        "local subgroup order, conjugacy representatives, labeled subgroups (12 restricted to A4)"
    )
    for row in sizes:
        print(*row)
    assert {i for i in range(5, 1297) if 1296 % i == 0 and i % 8 and i % 9} == {6, 12}
    assert {i for i in range(1, 5) if 2 * i >= 5} == {3, 4}


def facet(v):
    return min(v) == 0 and max(v) > 0 and fullrank(v) == 48


def cg_example():
    # Negative of the <= 0 expression in Collins-Gisin, Eq. (42).
    # We put the party with marginal penalties 2,1,0 on rows.
    xx = ((1, 1), (1, 0))
    yy = ((0, 1), (1, 1))
    zz = ((0, 1), (0, 0))
    blocks = ((xx, xx, yy), (xx, yy, yy), (yy, yy, zz))
    c = [0, 1, 1, 0, 0, 0, 0]
    for x, a in product(R, range(2)):
        c.append(2 - x)
        c.extend(
            (-1 if x + y <= 2 else 1) * blocks[x][y][a][b]
            for y, b in product(R, range(2))
        )
    u = values(c)
    assert extract(u) == tuple(c) and essential(u) and facet(u)
    assert u.count(0) == 123 and max(u) == 4
    assert len(stabilizer(u)) == canonical(u)[1] == 2
    return u


def negative_controls():
    p = tuple(int(0 in e) for e in events)
    marg = tuple(int(a[0] == 0) for a, b in X)
    assert facet(p) and not essential(p)
    assert not facet(marg) and fullrank(marg) == 42
    assert not facet(tuple(-x for x in p)) and not facet(tuple(x + 1 for x in p))
    # On projection to a single marginal its positivity is a facet, downstairs only.
    dim, rr = dd([(1, 0), (1, 1)])
    assert dim == 1 and (0, 1) in rr and tuple((0, 1)[x] for x in marg) == marg
    print(
        "controls - cell positivity is a facet but fails separation, marginal ranks 1 projected / 42 full"
    )
    # A square projection checks adjacency: diagonal pairs must not contribute.
    d, rays = dd([(1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1)])
    assert (
        d == 2
        and len(rays) == 4
        and set(rays) == {(0, 1, 0, 1), (1, 0, 1, 0), (0, 0, 1, 1), (1, 1, 0, 0)}
    )
    # Test the bit-sliced count against explicit intersection cardinalities.
    incidence = [sum(1 << j for j in range(1024) if j & (1 << k)) for k in range(10)]
    allowed = sum(1 << j for j in range(1024) if j % 3)
    for m in range(12):
        for x in (0, 1, 3, 17, 82, 255, 513, 702, 1023):
            assert list(large_common(x, incidence, m, allowed)) == [
                j for j in range(1024) if j % 3 and (x & j).bit_count() >= m
            ]
    print(
        "controls - reversed sign and strict offset rejected, square rays and bit counts checked"
    )


def count_family(found, detail):
    # A second, direct stabilizer computation for every output class.
    data = []
    for key, (s, v) in sorted(found.items()):
        c = extract(v)
        assert len(c) == 49 and values(c) == v and gcd(*c) == 1 and gcd(*v) == 1
        assert facet(v) and essential(v)
        g = stabilizer(v)
        assert len(g) == s and s >= 5 and 3359232 % s == 0
        shifts = sum(not r and L[x] == L[y] == "333" for x, y, r in g)
        assert shifts in (0, 2)
        swap = sum(r for x, y, r in g)
        assert swap * 2 in (0, s)
        active = marginal_info(v)
        data.append((s, shifts, swap, active, v))
    expected = {6: 68, 8: 63, 12: 11, 16: 1, 18: 3, 24: 1}
    assert len(data) == 147 and Counter(t[0] for t in data) == expected
    assert Counter(t[3] for t in data) == {0: 40, 2: 5, 3: 1, 4: 11, 5: 8, 6: 82}
    print(
        "stabilizer, classes, images/class, labeled, classes admitting exchange, classes with a marginal"
    )
    by_s = []
    for s, n in expected.items():
        rows = [r for r in data if r[0] == s]
        a = sum(bool(r[2]) for r in rows)
        b = sum(bool(r[3]) for r in rows)
        by_s.append((a, b))
        print(s, n, 3359232 // s, n * 3359232 // s, a, b)
    assert by_s == [(58, 37), (51, 62), (10, 8), (1, 0), (3, 0), (1, 0)]
    assert all(3359232 // s >= 839808 for s in (1, 2, 3, 4))
    print(
        "classes with 0 through 6 marginal settings",
        *[sum(r[3] == j for r in data) for j in range(7)],
    )
    assert len(detail) == 1
    diag = next(iter(detail))
    assert found[diag][0] == 12
    total = lambda subset: (len(subset), sum(3359232 // s for s, *_ in subset))
    all_stats = [
        total(data),
        total([t for t in data if t[2]]),
        total([t for t in data if t[3]]),
        total([t for t in data if t[1]]),
        total([t for t in data if t[4] == found[diag][1]]),
        total([t for t in data if not t[1] and t[4] != found[diag][1]]),
    ]
    assert all_stats == [
        (147, 68514336),
        (124, 57596832),
        (107, 48988800),
        (34, 16936128),
        (1, 279936),
        (112, 51298272),
    ]
    for label, res in zip(
        (
            "all",
            "admits exchange",
            "has marginal",
            "contains a shift",
            "admits simultaneous S3 settings",
            "outside both families",
        ),
        all_stats,
    ):
        print(label, *res)
    assert sum(3359232 // s * shifts for s, shifts, *_ in data) == 64 * 529254
    print("labeled facets fixed by one specified simultaneous outcome shift", 529254)
    top = [v for s, _, _, _, v in data if s == 24]
    assert len(top) == 1 and top[0].count(0) == 81 and max(top[0]) == 6
    assert extract(top[0]) == (
        4,
        0,
        0,
        -2,
        0,
        0,
        -2,
        -1,
        -2,
        -1,
        2,
        1,
        2,
        1,
        -1,
        -1,
        -2,
        1,
        2,
        1,
        2,
        -3,
        4,
        2,
        1,
        -1,
        1,
        2,
        -3,
        2,
        4,
        2,
        1,
        -1,
        1,
        2,
        -2,
        -1,
        -1,
        -2,
        -1,
        1,
        2,
        -1,
        -2,
        1,
        -1,
        -2,
        -1,
    )
    # Perturb, relabel and remove an actual entry. The controls use exact keys.
    z = top[0]
    invalid = list(extract(z))
    invalid[0] -= 1
    assert min(values(invalid)) == -1 and not facet(values(invalid))
    y = tuple(z[27 * V[975][b] + V[768][a]] for a in range(27) for b in range(27))
    assert y != z and canonical(y) == canonical(z)
    assert primitive(tuple(2 * x for x in z)) == z

    def complete_catalog(coeffs):
        seen = set()
        for row in coeffs:
            u = primitive(values(row))
            if not essential(u) or min(u) < 0:
                return False
            key, _ = canonical(u)
            if key in seen or key not in found:
                return False
            seen.add(key)
        return seen == set(found)

    catalog = [extract(v) for *_, v in data]
    assert complete_catalog(catalog)
    cg = cg_example()
    assert canonical(cg)[0] not in found
    assert not complete_catalog(catalog[:-1] + [extract(cg)])
    print("Collins-Gisin Eq. (42) - 123 tight, rank 48, stabilizer 2, outside census")
    assert not complete_catalog(catalog[:-1])
    assert not complete_catalog(catalog[:-1] + [catalog[0]])
    assert not complete_catalog(catalog[:-1] + [invalid])
    print(
        "controls - perturbed coefficient, swapped relabeling, rescaling, missing and duplicate classes checked"
    )
    print(
        "class, stabilizer order, number tight, max slack, shift elements, exchanging elements, marginal settings, 49 coefficients"
    )
    for i, (s, shifts, swap, m, v) in enumerate(data, 1):
        print(i, s, v.count(0), max(v), shifts, swap, m, *extract(v))


def main():
    model_checks()
    negative_controls()
    G = subgroups()
    group_checks(G)
    C = partitions(G)
    found = {}
    detail = set()
    diag = tuple(i for i, w in enumerate(W) if all(w[j] % 3 == j % 3 for j in range(9)))
    assert len(diag) == 6
    results = {k: [0] * 4 for k in TYPES}
    print(
        "projection, affine dimension, distinct points, rays, separating facets, retained centralizer orbits, new classes"
    )
    for i, (rows, (n, H, K, f, t)) in enumerate(C.items(), 1):
        d, nr, hist, kept = scan(rows, n, H, K, f, t)
        before = len(found)
        for v in kept:
            key, s = canonical(v)
            if key in found:
                assert s == found[key][0]
            else:
                found[key] = (s, v)
            if H == K == diag and t is None and all(f[h] == h for h in H):
                assert (d, nr, hist[48]) == (12, 1002, 36)
                detail.add(key)
        new = len(found) - before
        print(i, d, len(set(rows)), nr, hist[48], len(kept), new, flush=True)
        q = results[len(H), t is not None]
        for j, x in enumerate((nr, hist[48], len(kept), new)):
            q[j] += x
    assert list(results.values()) == [
        [9967, 1024, 37, 22],
        [2936, 208, 24, 13],
        [459, 162, 18, 3],
        [25, 0, 0, 0],
        [22839, 10782, 192, 58],
        [9264, 1168, 146, 51],
    ]
    for k in TYPES:
        print("subtotal", *k, *results[k])
    totals = tuple(map(sum, zip(*results.values())))
    assert totals == (45490, 13344, 417, 147)
    print("total rows across projections", *totals)
    count_family(found, detail)
    print("PASS")


if __name__ == "__main__":
    main()
