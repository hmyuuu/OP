#!/usr/bin/env python3
"""PC-010741. Exact finite certificates for the vacuum consistency problem.
Run with python3 -I -B. No input files, downloads, packages or random seeds.
A polynomial maps sorted tuples of Gram pairs to rational coefficients.
A five-loop integral key is (core index, sorted extra powers, Gram monomial).
"""
from itertools import combinations, combinations_with_replacement as cwr, product
from collections import Counter
from fractions import Fraction as F

from math import gcd, lcm
from functools import cache
from itertools import permutations


# I. Six-loop graphs and rational polynomial constraints
def adj(g):
    a = [set() for _ in range(max((max(e) for e in g)) + 1)]
    for i, j in g:
        a[i].add(j)
        a[j].add(i)
    return a


def iso(g, h):
    if len(adj(g)) != len(adj(h)):
        return
    a, b = (adj(g), adj(h))
    p = {}

    def step():
        if len(p) == len(a):
            yield tuple(map(p.get, range(len(a))))
            return
        i = max((i for i in range(len(a)) if i not in p), key=lambda i: (len(a[i] & p.keys()), len(a[i])))
        for j in range(len(b)):
            if len(a[i]) == len(b[j]) and j not in p.values() and all(((k in a[i]) == (l in b[j]) for k, l in p.items())):
                p[i] = j
                yield from step()
                del p[i]
    yield from step()


def unique(gs):
    keep = []
    for g in gs:
        if not any((next(iso(g, h), None) for h in keep)):
            keep.append(g)
            yield g


def cubic():
    """Fix vertices in increasing order. Equal partial neighborhoods give interchangeable future vertices."""
    a = [set() for _ in range(10)]

    def step(i):
        if i == 10:
            yield tuple(((v, w) for v in range(10) for w in sorted(a[v]) if v < w))
            return
        candidates = [v for v in range(i + 1, 10) if len(a[v]) < 3 and (not a[v] & a[i])]
        for c in combinations(candidates, 3 - len(a[i])):
            if any((w < v and a[w] == a[v] and (w not in c) for w in candidates for v in c)):
                continue
            for j in c:
                a[i].add(j)
                a[j].add(i)
            yield from step(i + 1)
            for j in c:
                a[i].remove(j)
                a[j].remove(i)
    yield from step(0)


def pinch(g):
    for x, y in g:

        def f(i):
            return x if i == y else i - int(i > y)
        h = tuple(sorted((tuple(sorted((f(i), f(j)))) for i, j in g if (i, j) != (x, y))))
        a = adj(h)
        if not any((a[i] & a[j] for i, j in h)):
            yield h


def cycles(g):
    """All oriented simple cycles up to reversal and cyclic shifts, with edge signs."""
    a = adj(g)

    def walk(s, path):
        for i in a[path[-1]]:
            if i == s and len(path) > 2 and (path[1] < path[-1]):
                yield dict(zip([tuple(sorted((v, w))) for v, w in zip(path, path[1:] + [i])], [1 if v < w else -1 for v, w in zip(path, path[1:] + [i])]))
            if i > s and i not in path:
                yield from walk(s, path + [i])
    return sorted((c for i in range(len(a)) for c in walk(i, [i])), key=len)


def elim(rows):
    piv = {}
    for r in rows:
        r = {i: v for i, v in r.items() if v}
        while r:
            i = min(r)
            v = r[i]
            if i not in piv:
                piv[i] = {j: F(x, v) for j, x in r.items()}
                break
            for j, x in piv[i].items():
                if (w := (r.get(j, 0) - x * v)):
                    r[j] = w
                else:
                    r.pop(j, None)
    return piv


@cache
def support_table(g):
    return supports(g, cycles(g))


def supports(g, c):
    """Unions of cycles, graded by actual cycle rank via a spanning forest."""
    d = {frozenset()}
    for t in c:
        d.update([s.union(t) for s in d])
    return {s: len(bas(sorted(s))[0]) for s in sorted(d, key=lambda a: (len(a), sorted(a))) if s}


def graphs():
    g = list(unique(cubic()))
    for _ in range(3):
        yield g
        g = list(unique((h for t in g for h in pinch(t))))


def bas(g):
    """Chord basis of integer flows on a simple graph, by fundamental cycles."""
    forest = []
    chords = []
    p = list(range(len(adj(g))))
    for x, y in g:
        if p[x] == p[y]:
            chords.append((x, y))
        else:
            forest.append((x, y))
            p = [p[y] if i == p[x] else i for i in p]

    def row(e):
        c = cycles(forest + [e])[0]
        return {u: k * c[e] for u, k in c.items()}
    b = list(map(row, chords))
    return (chords, {e: tuple((t.get(e, 0) for t in b)) for e in g})


def mon(n, k):
    return list(cwr(cwr(range(n), 2), k))


def trans(vectors, m):
    """Expand a Gram monomial under a linear substitution of the vector variables."""
    t = {(): 1}
    for i, j in m:
        u = Counter()
        for a, x in enumerate(vectors[i]):
            for b, y in enumerate(vectors[j]):
                if x * y:
                    pair = (min(a, b), max(a, b))
                    for l, z in t.items():
                        u[tuple(sorted(l + (pair,)))] += x * y * z
        t = u
    return {a: b for a, b in t.items() if b}



def constraints(g, hh, auto=False):
    """Generate either automorphism equations or hard-degree bounds on complete supports."""
    k = len(g) - 13
    ch, vec = bas(g)
    if auto:
        group = set(iso(g, g))
        iden = tuple(range(len(adj(g))))
        done = {iden}
        while done != group:
            p = min(group - done)
            todo = [p]
            while todo:
                w = todo.pop()
                if w not in done:
                    todo.extend((tuple((w[i] for i in a)) for a in done))
                    done.add(w)
            v = [tuple(((1 if p[i] < p[j] else -1) * x for x in vec[tuple(sorted((p[i], p[j])))])) for i, j in ch]
            yield ('aut', v)
        return
    cs = cycles(g)
    for s, h in sorted(support_table(g).items(), key=lambda x: len(x[0])):
        if h not in hh:
            continue
        cap = 2 * (len(s) - [0, 4, 7, 9, 11, 12][h])
        if cap >= 2 * k:
            continue
        d = elim((c for c in cs if c.keys() <= s))
        assert len(d) == h
        v = [tuple((int(i == j) for j in range(6))) + tuple((c.get(ch[i], 0) for c in d.values())) for i in range(6)]
        yield (cap, v)


def null(ms, piv):
    for i in range(len(ms)):
        if i not in piv:
            w = {i: 1}
            for j in sorted(piv, reverse=True):
                x = -sum((v * w.get(t, 0) for t, v in piv[j].items()))
                if x:
                    w[j] = x
            yield {ms[j]: v for j, v in w.items()}

# II. Deletion and linear algebra in Gram variables
def cores(g):
    """Delete one edge, then suppress any bivalent endpoints."""
    a = adj(g)
    for e in g:
        h = list(g)
        h.remove(e)
        u = list(range(len(a)))
        for j in e:
            if len(a[j]) == 3:
                i, k = sorted(a[j] - set(e))
                h.remove(tuple(sorted([i, j])))
                h.remove(tuple(sorted([k, j])))
                h.append((i, k))
                u.remove(j)
        yield (e, tuple(sorted(((u.index(i), u.index(j)) for i, j in h))))


def add(r, s, b=1):
    for k, v in s.items():
        a = r.get(k, 0) + v * b
        if a:
            r[k] = a
        else:
            r.pop(k, None)
    return r


def contract(w, r):
    t = {}
    for i, x in r.items():
        add(t, w[i], x)
    return t


def restrict(bs, cap, v):
    table = {}
    for j, z in enumerate(bs):
        for m, x in z.items():
            if m not in table:
                u = trans(v, m)
                if cap == 'aut':
                    u[m] = u.get(m, 0) - 1
                table[m] = {a: b for a, b in u.items() if cap == 'aut' or sum((t >= 6 for e in a for t in e)) > cap}
        yield {a: b for a, b in contract(table, z).items()}


def ker(bs, conds):
    """Intersect successive kernels by exact elimination in the current basis."""
    for cap, v in conds:
        rows = {}
        for j, z in enumerate(restrict(bs, cap, v)):
            for a, x in z.items():
                rows.setdefault(a, {})[j] = x
        p = elim(rows.values())
        if p:
            bs = [contract(bs, r) for r in null(range(len(bs)), p)]
        if not bs:
            break
    return bs


def normal(v):
    return min(v, tuple((-x for x in v)))


@cache
def dot(x, y):
    return {a[0]: v for a, v in trans([x, y], ((0, 1),)).items()}


def substitute(p, v):
    return contract({m: trans(v, m) for m in p}, p)


def unit(i, n=5):
    return tuple((int(j == i) for j in range(n)))


def edge(p, e):
    return tuple(sorted((p[i] for i in e)))


def apply(x, M):
    return tuple((sum((a * b for a, b in zip(x, c))) for c in zip(*M)))


def index(v, x):
    return next((i for i, y in enumerate(v) if normal(y) == normal(x)))
# III. Five-loop cores, chord charts, symmetry and pinches
# Parallel lists store the graph, routed lines, chords, automorphisms,
# irreducible scalar products and change of Gram coordinates.
G = []
vec = []
ch = []
aut = []
isp = []
conv = []


def edgePerm(g, h, p):
    """Lift a vertex map to all compatible bijections of individual edges."""
    groups = {}
    for l, e in enumerate(g):
        groups.setdefault(edge(p, e), []).append(l)
    mappings = []
    for e, ids in groups.items():
        z = [i for i, t in enumerate(h) if t == e]
        if len(z) != len(ids):
            return
        mappings.append([list(zip(ids, u)) for u in permutations(z)])
    for comb in product(*mappings):
        yield tuple((x for i, x in sorted(sum(comb, []))))


def autom(g, c, v):
    for p in iso(g, g):
        for z in edgePerm(g, g, p):
            yield (z, tuple((tuple(((1 if p[g[i][0]] < p[g[i][1]] else -1) * x for x in v[z[i]])) for i in c)))


def basis(g):
    """Route five independent loop momenta on a multigraph by stripping tree leaves."""
    tree = []
    cc = []
    p = list(range(len(adj(g))))
    for l, (x, y) in enumerate(g):
        if p[x] == p[y]:
            cc.append(l)
        else:
            tree.append(l)
            p = [p[y] if i == p[x] else i for i in p]
    v = [None] * len(g)
    for b, l in enumerate(cc):
        v[l] = unit(b)
    assert len(cc) == 5
    while tree:
        i = next((i for i in range(len(p)) if sum((i in g[l] for l in tree)) == 1))
        l = next((l for l in tree if i in g[l]))
        tree.remove(l)
        v[l] = tuple((-sum(((1 if g[l].index(i) == e.index(i) else -1) * v[t][b] for t, e in enumerate(g) if i in e and l != t)) for b in range(5)))
    return (cc, tuple(v))


@cache
def find(h):
    """Register a five-loop core up to isomorphism. Complete edge squares to Gram coordinates."""
    for k, g in enumerate(G):
        if len(g) == len(h):
            for p in iso(h, g):
                if (z := next(edgePerm(h, g, p), None)):
                    return (k, p, z)
    k = len(G)
    G.append(h)
    cc, v = basis(h)
    ch.append(cc)
    vec.append(v)
    aut.append(list(autom(h, cc, v)))
    for perm, U in aut[-1]:
        assert all((normal(apply(x, U)) == normal(v[perm[i]]) for i, x in enumerate(v)))
    l = [dot(x, x) for x in v]
    assert all((any(x) for x in v))
    if len(set(map(normal, v))) < len(v):
        isp.append([])
        conv.append(None)
        return (k, tuple(range(len(adj(h)))), tuple(range(len(h))))

    def solve():
        piv = {}
        for i, r in enumerate(l):
            r = r.copy()
            a = {i: 1}
            while r:
                j = min(r)
                b = r[j]
                if j not in piv:
                    piv[j] = ({t: F(c, b) for t, c in r.items()}, {t: F(c, b) for t, c in a.items()})
                    break
                add(r, piv[j][0], -b)
                add(a, piv[j][1], -b)
            assert r
        x = {}
        for j in reversed(sorted(piv)):
            r, a = piv[j]
            for t, c in r.items():
                if t in x:
                    add(a, x[t], -c)
            x[j] = a
        return x
    yy = solve()
    ii = [s for s in cwr(range(5), 2) if s not in yy]
    isp.append(ii)
    l.extend(({s: 1} for s in ii))
    conv.append(solve())
    for gram, row in conv[-1].items():
        assert contract(l, row) == {gram: 1}
    return (k, tuple(range(len(adj(h)))), tuple(range(len(h))))


@cache
def pinchmap(k, i):
    """Contract edge i and compute the unimodular change to representative momenta."""
    g = G[k]
    x, y = g[i]

    def f(j):
        return x if j == y else j - int(j > y)
    t = [tuple(sorted((f(a), f(b)))) for a, b in g]
    h = tuple(t[:i] + t[i + 1:])
    if any((a == b for a, b in h)):
        return None
    j, p, z = find(h)
    perm = list(z)
    perm.insert(i, -1)
    v = vec[k]
    M = tuple((tuple(((1 if p[f(g[l][0])] < p[f(g[l][1])] else -1) * a for a in v[l])) for e in ch[j] for l in [perm.index(e)]))

    def inv():
        r = elim((dict(enumerate(x + unit(n))) for n, x in enumerate(M)))
        m = [None] * 5
        for n in range(4, -1, -1):
            m[n] = tuple((int(r[n].get(5 + l, 0) - sum((m[z][l] * r[n].get(z, 0) for z in range(n + 1, 5)))) for l in range(5)))
        return tuple(m)
    w = inv()
    assert tuple((apply(x, w) for x in M)) == tuple((unit(l) for l in range(5)))
    assert all((normal(apply(a, w)) == normal(vec[j][perm[l]]) for l, a in enumerate(v) if l != i))
    return (j, perm, w)


def deleted(g, bs):
    """Sum every codimension-one restriction, retaining powers and numerator substitutions."""
    c, v = bas(g)
    res = [{} for _ in bs]
    for e, h in cores(g):
        k, p, _ = find(h)
        a = adj(g)
        u = [i for i in range(len(a)) if i not in e or len(a[i]) != 3]

        def mapline(r, s):
            if (r, s) == e:
                return (0,) * 5
            if r not in u:
                r = next(iter(a[r] - {s} - set(e)))
            if s not in u:
                s = next(iter(a[s] - {r} - set(e)))
            r, s = (p[u.index(r)], p[u.index(s)])
            return tuple(((1 if r < s else -1) * x for x in vec[k][G[k].index((min(r, s), max(r, s)))]))
        M = tuple((mapline(*f) for f in c))
        assert all((mapline(*f) == apply(v[f], M) for f in g))
        counts = Counter((index(vec[k], mapline(*f)) for f in g if f != e)) - Counter((index(vec[k], x) for x in vec[k]))
        dots = tuple(sorted(counts.elements()))
        assert len(dots) == len(g) - 1 - len(h)
        for l, z in enumerate(bs):
            add(res[l], {(k, dots, m): x for m, x in substitute(z, M).items()})
    return res


def tup(r):
    return tuple(sorted(r))


def rem(d, i):
    a = list(d)
    a.remove(i)
    return tuple(a)


@cache
def canon(k, d):
    dd, w = min(((tup((p[i] for i in d)), M) for p, M in aut[k]))
    if d == dd:
        w = tuple((unit(i) for i in range(5)))
    return (dd, w)


@cache
def reduce(k, d, m):
    """Canonicalize a decorated term, moving dots and cancelling numerator factors recursively."""
    if conv[k] is None:
        i = next((l for l, x in enumerate(vec[k]) if index(vec[k], x) < l))
        j, p, w = pinchmap(k, i)
        assert all((index(vec[k], vec[k][y]) != i for y in d + (i,)))
        return reducepoly(j, tup((p[index(vec[k], vec[k][y])] for y in d + (i,))), trans(w, m))
    dd, w = canon(k, d)
    if d != dd:
        return reducepoly(k, dd, trans(w, m))
    if not m:
        return {(k, d, ()): 1}
    for l, b in enumerate(m):
        if b in isp[k]:
            continue
        a = m[:l] + m[l + 1:]
        out = {}
        for i, x in conv[k][b].items():
            if i >= len(G[k]):
                r = reduce(k, d, tup(a + (isp[k][i - len(G[k])],)))
            elif i in d:
                r = reduce(k, rem(d, i), a)
            else:
                t = pinchmap(k, i)
                if t is None:  # The pinch creates a factorized tadpole.
                    r = {}
                else:
                    j, p, W = t
                    r = reducepoly(j, tup((p[y] for y in d)), trans(W, a))
            add(out, r, x)
        return out
    return {(k, d, m): 1}


def reducepoly(k, d, q):
    out = {}
    for b, v in q.items():
        add(out, reduce(k, d, b), v)
    return out


def full(r):
    out = {}
    for (k, d, m), v in r.items():
        add(out, reduce(k, d, m), v)
    return out

# IV. Exact five-loop integration-by-parts system
def sym(k, d, m):
    for p, M in aut[k]:
        if tup((p[i] for i in d)) == d:
            yield add(reducepoly(k, d, trans(M, m)), reduce(k, d, m), -1)


def ibp(k, d, m, dimension=F(24, 5)):
    """All linear loop changes on one homogeneous seed."""
    for i in range(5):
        for j in range(5):
            out = {}
            if i == j:
                add(out, reduce(k, d, m), dimension)
            for b, e in enumerate(m):
                if i in e:
                    a = tuple(sorted((rem(e, i)[0], j)))
                    add(out, reduce(k, d, tup(m[:b] + m[b + 1:] + (a,))), e.count(i))
            for b, x in enumerate(vec[k]):
                if x[i]:
                    for a, y in dot(x, unit(j)).items():
                        add(out, reduce(k, tup(d + (b,)), tup(m + (a,))), -2 * x[i] * (d.count(b) + 1) * y)
            if out:
                yield out


@cache
def prio(t):
    k, d, m = t
    return (-len(G[k]), -len(d), k, d, m)


def integerize(r):
    a = lcm(*(x.denominator for x in r.values()))
    return {k: x.numerator * (a // x.denominator) for k, x in r.items() if x}


def normrow(r):
    z = gcd(*r.values())
    return r if z == 1 else {k: x // z for k, x in r.items()}


def feed(piv, r):
    """Exact sparse integer elimination. Swap in a shorter pivot whenever possible."""
    while r:
        i = min(r, key=prio)
        if i not in piv:
            piv[i] = normrow(r)
            return
        s = piv[i]
        if len(r) < len(s):
            piv[i] = s2 = normrow(r)
            r = s
            s = s2
        v = r[i]
        w = s[i]
        z = gcd(w, v)
        w //= z
        v //= z
        if w != 1:
            r = {k: x * w for k, x in r.items()}
        add(r, s, -v)
        if r and v.bit_length() > 64:
            r = normrow(r)


def generate(piv, k, n, ib):
    g = G[k]
    rows = []
    for d in cwr(range(len(g)), n):
        if d != canon(k, d)[0]:
            continue
        for m in cwr(isp[k], len(g) + n - 12):
            for r in sym(k, d, m):
                if r:
                    rows.append(integerize(r))
            if ib:
                for r in ibp(k, d, m):
                    rows.append(integerize(r))
    for r in sorted(rows, key=len):
        feed(piv, r)


def run(piv, a, b, n):
    """Saturate the specified finite range of seed topologies, including new pinches."""
    done = set()
    while True:
        xs = [k for k, g in enumerate(G) if conv[k] is not None and a <= len(g) <= b and (k not in done)]
        if not xs:
            break
        k = min(xs, key=lambda k: (len(G[k]), -len(aut[k])))
        done.add(k)
        for z in reversed(range(12 - len(G[k]), n + 1)):
            generate(piv, k, z, z < n)


def memo(piv):
    """Use back substitution to express any row in the remaining formal symbols."""

    @cache
    def go(i):
        if i not in piv:
            return {i: 1}
        r = {}
        for j, x in piv[i].items():
            if i != j:
                add(r, go(j), -F(x, piv[i][i]))
        return r

    def ev(row):
        a = {}
        for k, x in row.items():
            add(a, go(k), x)
        return a
    return ev


def phase2(piv, k):
    """Project seeds through the previous echelon system before adding new rows."""
    ev = memo(piv.copy())
    rows = []
    for d in cwr(range(11), 2):
        if d != canon(k, d)[0]:
            continue
        for m in cwr(isp[k], 1):
            for r in ibp(k, d, m):
                rows.append(integerize(ev(r)))
    for r in sorted(rows, key=len):
        feed(piv, r)

# V. Three-loop hard terms and their integration by parts
E3 = list(combinations(range(4), 2))
X3 = [tuple((int(j == k) - int(i == k) for k in range(1, 4))) for i, j in E3]
P3 = [tuple((E3.index(edge(p, e)) for e in E3)) for p in permutations(range(4))]


@cache
def chart3(vectors):
    """Embed hard edge directions in the differences of four points, one fixed at zero."""
    for v in permutations(X3, 3):
        for a, b in product([1, -1], repeat=2):
            M = (v[0], tuple((x * a for x in v[1])), tuple((x * b for x in v[2])))
            if len(elim((dict(enumerate(t)) for t in M))) < 3:
                continue
            if all((normal(apply(x, M)) in L3 for x in vectors)):
                return M
    raise ValueError
L3 = {normal(x): i for i, x in enumerate(X3)}


@cache
def canon3(d):
    return min((tuple((d[i] for i in p)) for p in P3))


def lin3(i, j):
    if i == j:
        return {i: 1}
    return {i: F(1, 2), j: F(1, 2), E3.index(tuple(sorted((i + 1, j + 1)))): F(-1, 2)}


def simple3(d, m):
    s = {d: 1}
    for i, j in m:
        r = {}
        for v, y in s.items():
            for k, x in lin3(i, j).items():
                w = list(v)
                w[k] -= 1
                add(r, {tuple(w): x}, y)
        s = r
    out = {}
    for v, y in s.items():
        add(out, {canon3(v): y})
    return out


def proj3(g, bs):
    """Sum just the earliest possible homogeneous three-loop hard terms, at D=16/3."""
    ch, _ = bas(g)
    res = [{} for _ in bs]
    for s, h in support_table(g).items():
        if h != 3 or len(s) != len(g) - 5:
            continue
        c, v = bas(sorted(s))
        M = chart3(tuple(sorted(set(map(normal, v.values())))))
        assert abs(sum((M[0][j] * (M[1][(j + 1) % 3] * M[2][(j + 2) % 3] - M[1][(j + 2) % 3] * M[2][(j + 1) % 3]) for j in range(3)))) == 1
        counts = Counter((L3[normal(apply(z, M))] for z in v.values()))
        d = tuple((counts[i] for i in range(6)))
        V = tuple((apply(v.get(e, (0,) * 3), M) for e in ch))
        for r, b in zip(res, bs):
            t = substitute(b, V)
            for m, x in t.items():
                add(r, simple3(d, m), x)
    return res


def ibp3(d):
    for i in range(3):
        for j in range(3):
            r = {d: F(16, 3)} if i == j else {}
            for t, z in enumerate(X3):
                if z[i] * d[t]:
                    a = list(d)
                    a[t] += 1
                    for l, b in enumerate(z):
                        if b:
                            add(r, simple3(tuple(a), [(l, j)]), -2 * b * z[i] * d[t])
            yield r


def reduce3(q):
    p = {}
    seeds = set().union(*q)
    labels = seeds.copy()
    for d in sorted(seeds):
        for r in ibp3(d):
            labels.update(r)
            while r:
                j = min(r)
                if j not in p:
                    p[j] = r
                    break
                add(r, p[j], -F(r[j], p[j][j]))
    assert (len(seeds),len(labels)) == (12,54)
    for d in labels:
        assert sum(d)==8
        assert rank([dict(enumerate(z)) for z,a in zip(X3,d) if a>0])==3
    out = []
    for a in q:
        r = a.copy()
        s = {}
        while r:
            j = min(r)
            if j not in p:
                s[j] = r.pop(j)
            else:
                add(r, p[j], -F(r[j], p[j][j]))
        out.append(s)
    return out

# VI. Formal maximal-cut data and simultaneous linear systems
def cuts(data):
    """Reduce numerators modulo the degree-k part of the ideal of all edge squares."""
    out = []
    for i, (g, bs) in enumerate(data):
        c, v = bas(g)
        k = len(g) - 13
        if not k:
            out.extend(({} for _ in bs))
            continue
        if k:
            coeff = []
            for w in v.values():
                for m in mon(6, k - 1):
                    coeff.append({tuple(sorted(p + m)): x for p, x in trans([w], ((0, 0),)).items()})
            piv = elim(coeff)
        for r in bs:
            t = r.copy()
            z = {}
            while t:
                a = min(t)
                if a in piv:
                    add(t, piv[a], -t[a])
                else:
                    z[i, a] = t.pop(a)
            out.append(z)
    return out


def solve(b, indices, target):
    """Construct a preimage and a basis of relations for the indicated columns."""
    m = {}
    w = []
    for i in indices:
        t = b[i].copy()
        z = {i: 1}
        while t:
            u = min(t)
            if u not in m:
                m[u] = (t, z)
                break
            r, a = m[u]
            f = F(-t[u], r[u])
            add(t, r, f)
            add(z, a, f)
        if not t:
            w.append(z)
    t = target.copy()
    z = {}
    while t:
        u = min(t)
        if u not in m:
            return (None, w)
        r, a = m[u]
        f = F(t[u], r[u])
        add(t, r, -f)
        add(z, a, f)
    return (z, w)


# VII. Test vectors, rank certificates and deliberate corruptions
H = "01 02 03 14 15 24 26 37 38 47 58 59 68 69 79"
A = (
    0, 0, 0, 0, -9709449314936454, -25866238302165367, -17089034512958487,
    -25866238302165367, -25866238302165367, -9709449314936454,
    9709449314936454, 28788265880910480, 25106392114256376, 0,
    -2806192572197344, -17682059160507844, -8534412723139801,
    -31594458453107824, -18825873982323551, 28788265880910480,
    28788265880910480, 5728220150942457, 11456440301884914,
    -17331825579025566, 0, -46120091459936046, -23060045729968023,
    9709449314936454, 25699416761805733, 48926284032133390,
    10808516381025662, 43198063881190933, 20138018151222910,
    0, 0, 0, 0, 15837689545455787, 37403599241854031, 11856460381461790,
    -3629945032541784, -10066082637280912, 24415489025828006,
    67547308418624494, 20071773662828465, 3273311710197326,
    -15794302788223369, 7265742941744654, 0, 12207744512914003,
    24415489025828006, -1494136033569779, 13701880546483782, 0, 0,
)
C = (2, (), ())
W = (4, (), ())
TARGET = {C: 1, W: 3}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def reject(label, check, *args):
    try:
        check(*args)
    except ValueError as exc:
        print("REJECT", label, "-", exc)
        return
    raise AssertionError("undetected mutation " + label)


def encode(g):
    return " ".join("%d%d" % e for e in g)


def witness(coefficients):
    require(len(coefficients) == 55, "Gram coefficient count")
    u = {m: F(25*x, 4015113780033304)
         for m, x in zip(mon(4, 2), coefficients) if x}
    return substitute(u, [unit(1, 6), (0, 0, 1, 1, 0, 0),
                          (0, 0, -1, 0, 1, 0), unit(5, 6)])


def check_local(g, u):
    require(u and all(len(m) == len(g)-13 for m in u), "logarithmic degree")
    require(ker([u], constraints(g, [1])) == [u], "one-loop bound")
    require(ker([u], constraints(g, [], True)) == [u], "graph invariance")


def check_target(r):
    require(r == TARGET, "five-loop reduction")


def check_zero(r, reason):
    require(not r, reason)


def primitive_bounds(g):
    """Check positive proper sector exponents, in sixths, at D=13/3."""
    # The one-loop bound gives 4 - 13/6. At higher ranks even
    # charging the entire numerator usually suffices.
    minimum = 6*4 - 13
    for support, h in support_table(g).items():
        if not 2 <= h <= 5:
            continue
        charged = len(g)-13
        if h == 2 and len(g) == 15 and len(support) == 6:
            squares = [t for t in cycles(g) if len(t)==4 and t.keys() <= support]
            assert rank(squares) == 2
            charged = 0
        minimum = min(minimum, 6*(len(support)-charged) - 13*h)
    assert minimum > 0
    return minimum


def four_loop_test(g, local):
    """Individual homogeneous D=5 restrictions before summing or integrating."""
    degree = len(g)-13
    chords, _ = bas(g)
    free = [{m:1} for m in mon(6,degree)]
    maps = []
    for s, h in support_table(g).items():
        if h == 2 and len(s) < 6+degree:
            small = [t for t in cycles(g) if t.keys() <= s]
            assert len(s) in (6,7)
            assert rank([t for t in small if len(t)==4]) >= 1
            assert rank([t for t in small if len(t)<=len(s)-2]) == 2
        if h != 4:
            continue
        assert len(s) >= 10+degree
        if len(s) == 10+degree:
            _, v = bas(sorted(s))
            # cap -1 asks for the entire restricted polynomial to vanish.
            maps.append((-1, [v.get(e,(0,)*4) for e in chords]))
    assert not ker(local, maps)
    return len(maps), len(ker(free,maps))


def columns(left, right):
    return [dict([((0, k), v) for k, v in a.items()] +
                 [((1, k), v) for k, v in b.items()]) for a, b in zip(left, right)]


def rank(rows):
    return len(elim(rows))


def census():
    groups = list(graphs())
    assert list(map(len, groups)) == [6, 3, 2]
    data = []
    dims = []
    restriction = []
    print("id  |Aut|  one  invariant  one+two  edges")
    for group in groups:
        for g in group:
            ch6, routes = bas(g)
            assert len(ch6) == 6 and len(set(map(normal, routes.values()))) == len(g)
            assert all(any(v) for v in routes.values())
            assert all(len(t) >= 4 for t in cycles(g))
            assert all(len(s) >= len(g)-5 for s, n in support_table(g).items() if n == 3)
            ambient = [{m: 1} for m in mon(6, len(g)-13)]
            squares = elim(t for t in cycles(g) if len(t) == 4)
            if squares:
                matrix = [unit(i, 6) + tuple(t.get(e, 0) for t in squares.values())
                          for i, e in enumerate(ch6)]
                ambient = ker(ambient, [(0, matrix)])
            local = ker(ambient, constraints(g, [1]))
            invariant = ker(local, constraints(g, [], True))
            both = ker(local, constraints(g, [2]))
            assert rank(invariant) == len(invariant) and not both
            restriction.append(four_loop_test(g, local))
            dims.append((len(local), len(invariant)))
            print("%2d  %5d  %3d  %9d  %7d  %s" %
                  (len(data), len(list(iso(g,g))), len(local), len(invariant),
                   len(both), encode(g)))
            data.append((g, invariant))
    assert dims == [(6,2),(0,0),(9,5),(1,1),(31,11),(159,5),
                    (3,2),(1,1),(3,1),(1,1),(1,1)]
    assert [n for count,n in restriction] == [2,2,1,2,1,0,0,0,0,0,0]
    print("D=5 four-loop support counts", *[count for count,n in restriction])
    print("D=5 unrestricted kernel dimensions", *[n for count,n in restriction])
    print("D=5 kernels with one-loop condition all zero")
    return data


def check_cores():
    cube = tuple((i,j) for i,j in combinations(range(8),2) if i^j in (1,2,4))
    wagner = tuple((i,j) for i,j in combinations(range(8),2) if j-i in (1,4,7))
    assert next(iso(G[C[0]],cube), None) and next(iso(G[W[0]],wagner), None)
    assert [len(aut[k]) for k in (2,4)] == [48,16]
    assert encode(G[8]) == "01 02 03 12 14 25 26 34 35 46 56"
    assert encode(G[5]) == "01 02 03 04 12 15 26 35 36 45 46"


def verify_system(five, three, top):
    joint = columns(five[:24], three[:24])
    triple = columns(joint, top[:24])
    ranks = [rank(five[:24]),rank(three[:24]),rank(joint),rank(top[:24]),rank(triple)]
    assert ranks == [8,1,9,9,18]
    print("Cubic ranks (five, three, joint, cut, all)", *ranks)
    assert rank(five) == 8
    assert rank(five[28:]) == 2
    assert rank(five[28:] + [{C:1},{W:1}]) == 4
    print("Scalar columns plus C and W have formal rank 4")
    assert rank(five[8:19]) == 8 and rank(joint[8:19]) == 9
    assert rank(top[8:19]) == 3 and rank(triple[8:19]) == 10
    print("Single graph H ranks (five, joint, cut, all) 8 9 3 10")
    # Construct preimages by elimination, then substitute in the original columns.
    for target in [{C:1}, {W:1}, TARGET]:
        rhs = {(0,k):x for k,x in target.items()}
        sol, rel = solve(joint, range(8,19), rhs)
        assert sol and contract(joint, sol) == rhs and len(rel) == 2
        assert rank([contract(top,r) for r in rel]) == 1
        sol, rel = solve(triple, range(24), {(0,k):x for k,x in rhs.items()})
        assert sol and contract(five,sol) == target
        assert not contract(three,sol) and not contract(top,sol)
        assert len(rel) == 6
    rhs = {(0,k):x for k,x in TARGET.items()}
    sol, rel = solve(joint, range(24), rhs)
    assert len(rel)==15 and all(not contract(joint,r) for r in rel)
    assert rank([contract(top,r) for r in rel]) == 9
    print("C + 3W with three-loop cancellation: affine dimension 15, cut image 9")
    print("Zero-cut lifts of C, W and C + 3W verified")


def main():
    require(__debug__, "run without optimization flags")
    assert F(2*13, 6) == F(13,3) and 6*(F(13,3)-2)-6 == 8
    print("PC-010741 | rational vacuum identities | Partial Result")
    data = census()
    print("Minimum certified proper sector exponent in sixths",
          min(primitive_bounds(h) for h, _ in data))
    g, bs = data[4]
    assert encode(g) == H and encode(bas(g)[0]) == "24 47 58 68 69 79"
    u = witness(A)
    check_local(g, u)
    assert len(u) == 98 and rank(bs + [u]) == 11
    assert cuts([(g,[u])])[0]
    top = cuts(data)
    assert [rank(cuts([(h,b)])) for h,b in data[:6]] == [0,0,3,1,3,2]

    q3 = [r for h,b in data for r in proj3(h,b)] + proj3(g,[u])
    assert rank(q3) == 7
    d3 = reduce3(q3)
    assert not d3.pop() and rank(d3) == 1
    print("Three-loop hard D=16/3 ranks before and after identities 7 1")

    raw = [r for h,b in data for r in deleted(h,b)]
    reduced = list(map(full,raw))
    check_cores()
    assert len(raw)==30
    piv = {}
    run(piv,10,12,2)
    run(piv,9,10,3)
    for k in (8,5):
        generate(piv,k,3,False)
        phase2(piv,k)
    assert all(i == min(r,key=prio) and r[i] for i,r in piv.items())
    evaluate = memo(piv)
    five = list(map(evaluate,reduced))
    print("Five-loop D=24/5 exact pivots", len(piv))
    assert len(piv)==11094
    for key in (C,W):
        assert evaluate({key:1}) == {key:1}
        assert all(not evaluate(r) for r in ibp(*key))
    verify_system(five, d3, top)
    # A separate route for the printed witness. No basis coordinates are used.
    example = deleted(g,[u])[0]
    check_target(evaluate(full(example)))
    print("Printed H numerator: 98 expanded monomials, nonzero cut, W3 = 0, W5 = C + 3W")

    reject("raise numerator degree", check_local, g, {((0,0),)*3:1})
    reject("insert hard square dependence", check_local, g, add(u.copy(), {((0,0),(0,0)):1}))
    reject("change first Gram coefficient", check_local, g, witness((1,)+A[1:]))
    reject("sign reversal", check_target, evaluate(full({k:-x for k,x in example.items()})))
    reject("change Wagner weight", check_target, {C:1,W:2})
    reject("omit cube projection", check_target, {W:3})
    # Remove the entire orbit contribution of one deleted edge, including dots.
    e, h = next(cores(g))
    k, _, _ = find(h)
    reject("omit one deletion core", check_target,
           evaluate(full({key:x for key,x in example.items() if key[0]!=k})))
    bad_ibp = next(ibp(*C, dimension=F(5)))
    reject("replace 24/5 by 5 in a diagonal derivative", check_zero,
           evaluate(bad_ibp), "invalid IBP identity")
    # Perturb by a different admissible numerator on H, preserving local power counting.
    j = next(i for i in range(8,19) if d3[i])
    extra = add(u.copy(), bs[j-8])
    check_local(g, extra)
    reject("mix in another admissible H numerator", check_zero,
           reduce3(q3[:-1]+proj3(g,[extra]))[-1], "three-loop hard term survives")
    print("PASS | 9 negative controls | no physical six-loop normalization inferred")


if __name__ == "__main__":
    main()
