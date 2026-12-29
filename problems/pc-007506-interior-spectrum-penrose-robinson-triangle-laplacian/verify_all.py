#!/usr/bin/env python3
"""PC-007506 | Exact counts for spectral gaps. See proof.md for the analytic argument.
Integer matrices store D times their entries. No files, numerical libraries or I/O
other than reporting to stdout. The columns of a port matrix are in side order.
"""
from functools import lru_cache
from math import isqrt
from fractions import Fraction as F


class Rejected(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


# A=0 and B=1. Each child lists apex, left and right labels in its own frame.
RULE = (
    (((0, 'lrd'), (1, 'dlp')), ('p', 'l', 'r', 'd')),
    (((1, 'edl'), (0, 'dpe'), (1, 'drp')), ('p', 'e', 'l', 'd', 'r')),
)


def pieces(t, x):
    tiles, b = RULE[t]
    w = []
    lab = b[b.index(x) - 1]
    while lab != b[(b.index(x) + 1) % len(b)] or not w:
        [(u, s)] = [(u, s) for u, s in tiles if lab in s and x in s and (not w or s != old)]
        old = s
        nextlab,  = set(s) - {lab, x}
        side = lambda a, b: next(i for i in range(3) if {s[i], s[(i + 1) % 3]} == {a, b})
        w.append((u, side(lab, x), side(x, nextlab)))
        lab = nextlab
    return tuple(w)


def reverse(w): return tuple((t, j, i) for t, i, j in w[::-1])


def canonical(w):
    return min(v[i:] + v[:i] for v in (w, reverse(w)) for i in range(len(v)))


def edge_name(a, b):
    t, i, x, y = a
    u, j, z, w = b
    require({x, y} == {z, w}, 'side labels')
    return min((t, i, u, j, int(x != z)), (u, j, t, i, int(x != z)))


def between(t, x, y):
    all_sides = []
    for u, lab in RULE[t][0]:
        for i, z in enumerate(lab):
            w = lab[(i + 1) % 3]
            if {x, y} == {z, w}: all_sides.append((u, i, z, w))
    return all_sides


def interior(t):
    for x in RULE[t][1]:
        for y in RULE[t][1]:
            if x < y:
                a = between(t, x, y)
                if len(a) == 2: yield edge_name(*a)


def trace(t, i):
    b = RULE[t][1]
    j = b.index('plr'[i])
    z = (b + b)[j:j + 3]
    if z[1] in 'plr':z = z[:2]
    return z


def steps(e):
    t, i, u, j, rev = e
    p = trace(t, i)
    q = trace(u, j)[::1 - 2 * rev]
    require(len(p) == len(q), 'subedge count')
    for a, b, x, y in zip(p, p[1:], q, q[1:]):
        s,  = between(t, a, b)
        (g, k, h, l),  = between(u, x, y)
        require(length(s[0], s[1]) == length(g, k), 'subedge metric')
        yield edge_name(s, (g, k, a if h == x else b, a if l == x else b))
    if len(p) == 3:
        v = pieces(u, q[1])
        yield canonical(pieces(t, p[1]) + (v if rev else reverse(v)))


def inflate(w):
    result = ()
    for t, i, j in w:
        if (i + 1) % 3 == j: result += pieces(t, 'plr'[j])
        else: result += reverse(pieces(t, 'plr'[i]))
    return canonical(result)


def offspring(a):
    if isinstance(a, int): return [u for u, _ in RULE[a][0]] + list(interior(a))
    if isinstance(a[0], int): return list(steps(a))
    return [inflate(a)]


def catalog():
    seen = {0, 1}
    while True:
        bigger = seen.union(*(offspring(a) for a in seen))
        if bigger == seen: break
        seen = bigger
    edges = sorted(x for x in seen if isinstance(x, tuple) and isinstance(x[0], int))
    words = sorted(x for x in seen if isinstance(x, tuple) and isinstance(x[0], tuple))
    return edges, words


def length(t, i):
    # Length exponent in powers of phi, relative to the leg.
    return (2 * t - 1) if i == 1 else 0


EDGES, words = catalog()
TYPES = [0, 1] + EDGES + words
# Checked below by the substitution recurrence. Units of 1/10.
FREQ=[(20,-10),(-10,10),(25,-15),(-30,20),(10,-5),(20,-10),
      (-15, 10), (-5, 5), (10, -5), (25, -15), (-40, 25), (65, -40),
      (-15, 10), (-105, 65), (10, -5), (47, -29), (18, -11)]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def times(a, b):
    u, v = a
    x, y = b
    return u * x + v * y, u * y + v * (x + y)


def minus(a, b):
    return a[0] - b[0], a[1] - b[1]


def metric(cut = (-1, 1)):
    # Coordinates in the two parent leg vectors, with parent legs of length phi.
    zero, one = (0, 0), (1, 0)
    p, l, r = (zero, zero), (one, zero), (zero, one)
    def split(a, b):
        return tuple(add(x, times(cut, minus(y, x))) for x, y in zip(a, b))
    for t, (tiles, _) in enumerate(RULE):
        pos = dict(p = p, l = l, r = r, d = split(p, r) if t == 0 else split(l, r), e = split(l, p))
        base2 = (1, 0) if t == 0 else (2, 3)
        for u, lab in tiles:
            for i, z in enumerate(lab):
                a, b = map(minus, pos[z], pos[lab[(i + 1) % 3]])
                sq = minus(times((1, 1), times(add(a, b), add(a, b))), times(base2, times(a, b)))
                want = { - 1: (2, -1), 0: (1, 0), 1: (1, 1)}[length(u, i)]
                require(sq == want, 'triangle metric')


def validate_freq(freq):
    require(len(EDGES) == 7 and len(words) == 8 and len(freq) == len(TYPES), 'catalog size')
    require(freq[:2] == [(20, -10), (-10, 10)], 'tile normalization')
    for x, (a, b) in zip(TYPES, freq):
        result = (0, 0)
        for y, f in zip(TYPES, freq):
            result = add(result, times(f, (offspring(y).count(x), 0)))
        require(result == times((1, 1), (a, b)), 'frequency equation')
    for w in words:
        require(sum(((1,2,2),(3,1,1))[t][(i if (j+1)%3==i else j)]
                    for t, i, j in w) == 10, 'full angle')


def mass(counts):
    require(len(counts) == len(FREQ), 'count length')
    a, b = (sum(coef * f[k] for coef, f in zip(counts, FREQ)) for k in range(2))
    for _ in range(LEVEL):
        a, b = times((a, b), (2, -1))
    return a, b  # numerator over 10 in the basis 1, phi

# One symmetric Schur step uses a rounded multiplier and rounded products.
# Each error is charged as an additive perturbation on the trailing variables.
LEVEL = 10
K = 56
D = 1 << K
W = 2 * K + 48
S = W // 8

@lru_cache(None)
def constants(n):
    ones = ((1 << (W * n)) - 1) // ((1 << W) - 1)
    return ones << (W - 1), (ones << (W - 1)) + (ones << (K - 1)), ones * ((1 << (W - K)) - 1), ones << (W - K - 1)


def pack(a):
    return int.from_bytes(b''.join((v + (1 << (W - 1))).to_bytes(S, 'little') for v in a), 'little') - constants(len(a))[0]


def unpack(x, n):
    b = (x + constants(n)[0]).to_bytes(S * n, 'little')
    return [int.from_bytes(b[i:i + S], 'little') - (1 << (W - 1)) for i in range(0, S * n, S)]


def ldl(M, k):
    n = len(M)
    require(0 <= k <= n < D and all(len(r) == n for r in M), 'matrix shape')
    require(M == transpose(M) and norm(M) < 1 << (W - 3), 'symmetric input and packing range')
    # Row i keeps j = n-1,...,i in order from low to high slots.
    R = [pack(row[i:][::-1]) for i, row in enumerate(M)]
    neg = 0
    err = 0
    for i in range(k):
        m = n - i - 1
        a = unpack(R[i], m + 1)
        d = a.pop()
        require(d != 0, 'nonzero pivot')
        neg += int(d < 0)
        if not m: break
        ma = max(map(abs, a))
        err += m * ((ma + D + 1) // 2)
        v = R[i] - (d << (W * m))
        for j, r in enumerate(reversed(a), i + 1):
            if r:
                h = (2 * r * D + d) // (2 * d)
                require(abs(h) * ma < (1 << (W - 2)), 'product range')
                length = n - j
                _, bias, mask, c = constants(length)
                R[j] -= (((v * h + bias) >> K) & mask) - c
    tail = [[0] * (n - k) for _ in range(n - k)]
    for i in range(n - k):
        a = unpack(R[i + k], n - k - i)
        for j, x in enumerate(reversed(a), i):
            tail[i][j] = tail[j][i] = x
    return neg, tail, err


def norm(A): return max((sum(map(abs, a)) for a in A), default = 0)


def sub(R, a, b):
    return [[R[i][k] for k in b] for i in a]


def transpose(A): return list(map(list, zip(*A)))


def zeros(n, m): return [[0] * m for _ in range(n)]


def put(M, i, j, X):
    for a, row in enumerate(X, i):
        M[a][j:j + len(row)] = row


def glue(mat, I, J, E):
    Z = I + E
    require(sorted(Z) == list(range(len(mat))) and sorted(J) == sorted(I), 'port partition')
    M = [[-v for v in row] for row in sub(mat, Z, Z)]
    for i, j in enumerate(J): M[i][I.index(j)] += D
    neg, N, err = ldl(M, len(I))
    return [[-v for v in row] for row in N], neg - len(I) // 2, err


def assemble(blocks):
    n = sum(len(R) for R, _ in blocks)
    mat = []
    sides = []
    for R, s in blocks:
        start = len(mat)
        sides.append([[i + start for i in a] for a in s])
        mat.extend([0] * start + row + [0] * (n - start - len(R)) for row in R)
    return mat, sides


def upgrade(rs, t):
    children, b = RULE[t]
    mat, port = assemble([rs[u] for u, s in children])
    sides = {}
    I = []
    J = []
    for (_, lab), pp in zip(children, port):
        for j, a in enumerate(pp):
            x, y = lab[j], lab[(j + 1) % 3]
            if (x, y) in sides or (y, x) in sides:
                z = sides.pop((x, y)) if (x, y) in sides else sides.pop((y, x))[::-1]
                require(len(a) == len(z), 'internal match')
                I += a + z
                J += z + a
            else: sides[x, y] = a
    E = []
    groups = []
    for i, x in enumerate(b):
        y = b[(i + 1) % len(b)]
        if x in 'plr': groups.append([])
        a = sides.pop((x, y)) if (x, y) in sides else sides.pop((y, x))[::-1]
        groups[-1] += list(range(len(E), len(E) + len(a)))
        E += a
    require(not sides, 'exhausted sides')
    R, idx, err = glue(mat, I, J, E)
    return (R, groups), idx, err


def triangles(p):
    rs = [([[D * 1000 // p] * 3 for _ in range(3)], [[0], [1], [2]])] * 2
    counts = [0, 0]
    error = 3 * D
    for _ in range(LEVEL):
        temp = [upgrade(rs, t) for t in (0, 1)]
        rs = [r for r, _, _ in temp]
        counts=[j+sum(counts[u] for u,_ in RULE[t][0])
                for t, (_, j, _) in enumerate(temp)]
        error += max(e for _, _, e in temp)
    require([[len(x) for x in s] for R, s in rs] == [[104, 64, 104], [104, 169, 104]], 'port counts')
    return rs, counts, F(error, D**2)

# One factor pair for each corner. Rows run outward from that corner.


def ray(rs, h):
    t, i, j = h
    a = rs[t][1][i]
    return a if (j + 1) % 3 == i else a[::-1]


def flip(h):
    t, i, j = h
    return t, i, 3 - i - j


def across(h):
    t, i, j = h
    return t, j, i


def factors(rs, tol):
    U = {}
    defect = 0
    for t, (R, s) in enumerate(rs):
        for i, j in ((0, 1), (1, 2), (2, 0)):
            h = t, i, j
            A = sub(R, ray(rs, h), ray(rs, across(h)))
            X = []
            Y = []
            while max(norm(A), norm(transpose(A))) > tol:
                require(len(X) < min(len(A), len(A[0])), "compression stopped")
                w, a, b = max((abs(v), a, b) for a, row in enumerate(A) for b, v in enumerate(row))
                r = isqrt(w * D)
                x = [row[b] * D // r for row in A]
                y = [v * D // r * (1 if A[a][b] > 0 else -1) for v in A[a]]
                A = [[v - (z * u + D // 2) // D for v, u in zip(row, y)] for row, z in zip(A, x)]
                X.append(x)
                Y.append(y)
            require(len(X) > 0, 'nonempty factors')
            defect=max(defect,max(norm(A),norm(transpose(A)))+
                       (len(X) * max(len(A), len(A[0])) + 1) // 2)
            U[h] = transpose(X)
            U[across(h)] = transpose(Y)
    row = max(norm(x) for x in U.values()) * 2
    col = max(norm(transpose(x)) for x in U.values())
    return U, F(2 * defect, D), F(max(row, col), D)

# Each of the two ends has two groups of auxiliary variables. First store
# both side groups at the chosen end, then both at the opposite end.


def edge(rs, U, e):
    a, b = e
    m = len(ray(rs, a))
    require(m == len(ray(rs, b)), 'macroedge match')
    hs = [a, b, flip(a), flip(b)]
    l = [len(U[h][0]) for h in hs]
    s = sum(l)
    M = zeros(2 * m + s, 2 * m + s)
    for k, h in enumerate(e):
        I = ray(rs, h)
        put(M, k * m, k * m, [[-v for v in row] for row in sub(rs[h[0]][0], I, I)])
    for i in range(m): M[i][m + i] = M[m + i][i] = D
    off = 2 * m
    for k, h in enumerate(hs):
        Y = U[h] if k < 2 else U[h][::-1]
        put(M, k % 2 * m, off, Y)
        put(M, off, k % 2 * m, transpose(Y))
        off += l[k]
    neg, F, err = ldl(M, 2 * m)
    return neg - m, err, F, l, hs


def endpoints(maps, A, l, hs):
    for k in (0, 1):
        I = list(range(sum(l[:2 * k]), sum(l[:2 * k + 2])))
        other = sorted(set(range(len(A))) - set(I))
        for r in (0, 1):
            m = l[2 * k]
            S = I[m:] + I[:m] if r else I
            key = tuple(hs[2 * k:2 * k + 2][::1 - 2 * r])
            local = sub(A, S, S)
            remote = [sum(abs(A[i][j]) for j in other) for i in S]
            if key not in maps:
                maps[key] = (local, remote)
            else:
                # Same type on both sides. Cover both orders, even if rounded
                # elimination has broken the interchange symmetry.
                B, rad = maps[key]
                for i, (a, b) in enumerate(zip(local, B)):
                    rad[i] = max(rad[i], remote[i] + sum(abs(x - y) for x, y in zip(a, b)))


def ends(w):
    for h, (t, i, j) in enumerate(w):
        u, r, s = w[h - 1]
        yield ((t, i, j), (u, s, r))


def edge_tables(rs, U):
    maps = {}
    counts = []
    error = 0
    for t, i, u, j, rev in EDGES:
        # At the start of side i the other incident side is i-1.
        e = ((t, i, (i - 1) % 3), (u, j, (j + 1 if rev else j - 1) % 3))
        cnt, err, A, l, hs = edge(rs, U, e)
        endpoints(maps, A, l, hs)
        counts.append(cnt)
        error = max(error, err)
    require(all(e in maps for w in words for e in ends(w)), 'oriented edge catalog')
    return maps, counts, F(error, D**2)


# Evaluate inertia of each cyclic matrix by first joining open chains.


def chain(U, maps, slack):
    @lru_cache(None)
    def join(es, mult):
        if len(es) == 1:
            e,  = es
            A, b = maps[e]
            M = [r[:] for r in A]
            for i, v in enumerate(b): M[i][i] += mult * (v + slack)
            return M, 0, 0
        p = len(es) // 2
        L, nl, el = join(es[:p], mult)
        R, nr, er = join(es[p:], mult)
        x = len(U[es[p - 1][0]][0])
        require(es[p][1] == across(es[p - 1][0]), 'corner pairing')
        y = len(L) - x
        z = len(R) - x
        M = zeros(2 * x + y + z, 2 * x + y + z)
        put(M, 0, 0, L)
        put(M, x + y, x + y, R)
        for i in range(x):
            M[i][-x + i] = M[-x + i][i] = D
        a = list(range(x)) + list(range(len(M) - x, len(M))) + list(range(x + y, x + y + z)) + list(range(x, x + y))
        neg, N, e = ldl(sub(M, a, a), 2 * x)
        return N, nl + nr + neg - x, max(el, er) + e
    def vertex(w, mult):
        es = tuple(ends(w))
        N, n0, er = join(es, mult)
        m = len(N) // 2
        require(es[0][1] == across(es[-1][0]) and len(N) == 2 * len(U[es[-1][0]][0]), 'cycle closure')
        M = [r[:] for r in N]
        for i in range(m):
            M[i][m + i] += D
            M[m + i][i] += D
        neg, _, e = ldl(M, 2 * m)
        return n0 + neg - m, e + er
    return vertex, join.cache_clear


def solve_endpoint(p):
    rs, tile, et = triangles(p)
    U, compression, u = factors(rs, D // 3000)
    maps, edgecount, ee = edge_tables(rs, U)
    require(ee < 1, 'auxiliary error')
    eta = et + compression + ee * (1 + u)**2/(1 - ee)
    require(eta < 1, 'port perturbation')
    delta = 3 * eta/(1 - eta)
    slack = D // 100000
    evaluate, clear = chain(U, maps, slack)
    vcount = []
    worst = 0
    for w in words:
        low, el = evaluate(w, -1)
        high, eh = evaluate(w, 1)
        worst = max(worst, el, eh)
        require(worst < slack * D, 'vertex rounding budget')
        require(low == high, 'equal vertex inertias')
        vcount.append(low)
    clear()
    counts = tile + edgecount + vcount
    def up(x):
        return (x.numerator + x.denominator - 1) // x.denominator
    print('x_milli', p, 'tile', tile, 'edge', edgecount, 'vertex', vcount)
    print('  ranks',[len(X[0]) for X in list(U.values())[::2]],
          'eta_ppm<=', up(eta * 10**6), 'delta_ppm<=', up(delta * 10**6),
          'vertex_error_ppb<=', up(F(worst * 10**9, D**2)), 'label_numerator', mass(counts), flush = True)
    return counts, delta

# Compare with a deliberately simple implementation on signed examples.


def scalar(M, k):
    B = [row[:] for row in M]
    neg = 0
    error = 0
    for _ in range(k):
        d = B[0][0]
        a = B[0][1:]
        neg += int(d < 0)
        m = len(a)
        error += m * ((max(map(abs, a), default = 0) + D + 1) // 2)
        C = zeros(m, m)
        for i in range(m):
            h = (F(a[i] * D, d) + F(1, 2)) // 1
            for j in range(i, m):
                C[i][j] = C[j][i] = B[i + 1][j + 1] - (F(h * a[j], D) + F(1, 2)) // 1
        B = C
    return neg, B, error


def self_test():
    for n in range(2, 15):
        M=[[((i+1)*(j+1)*197 % 181-90)*(D//173)+i+j for j in range(n)]
           for i in range(n)]
        for i in range(n):
            M[i][i] += (-1)**i * (n * D + 1)
        for k in (1, n // 2, n):
            require(ldl(M, k) == scalar(M, k), 'scalar Schur comparison')


def label_ok(c, expected):
    require(mass(c) == expected, 'label mismatch')


def radius_ok(d):
    require(d < F(1, 500), 'energy allowance')


def positive(pair):
    # 2(a+b phi) = 2a+b + b sqrt(5).
    a, b = pair
    c = 2 * a + b
    if b == 0:
        return c > 0
    if b > 0:
        return c >= 0 or 5 * b * b > c * c
    return c > 0 and c * c > 5 * b * b


def controls(c, label):
    def reject(name, test, reason):
        try:
            test()
        except Rejected as e:
            require(str(e) == reason, 'unexpected rejection')
            print('REJECT', name, '-', e)
            return
        raise Rejected('surviving mutation ' + name)
    reject('half cut', lambda: metric((F(1, 2), 0)), 'triangle metric')
    reject('reversed split alignment', lambda: list(steps((0, 2, 1, 0, 1))), 'subedge metric')
    reject('forgotten vertex', lambda: validate_freq(FREQ[:-1]), 'catalog size')
    reject('altered edge weight',lambda:validate_freq(FREQ[:3]+[(-29,20)]+FREQ[4:]),
           'frequency equation')
    reject('unpaired port', lambda: glue([[D, 0], [0, D]], [0, 1], [1, 1], []), 'port partition')
    reject('one-sided coupling', lambda: ldl([[D, D], [0, D]], 1), 'symmetric input and packing range')
    reject('zero pivot', lambda: ldl([[0, D], [D, 0]], 1), 'nonzero pivot')
    reject('oversized product', lambda: ldl([[1, D], [D, D]], 1), 'product range')
    reject('wrong tile inertia', lambda: label_ok([c[0] + 1] + c[1:], label), 'label mismatch')
    reject('lost energy margin', lambda: radius_ok(F(1, 500)), 'energy allowance')

# Rows are (lower and upper adjacency probes in thousandths, label numerator).
PROBES = [(1640, 1670, (46, -27)), (1290, 1339, (6, -2)), (320, 330, (45, -25))]


def main():
    metric()
    validate_freq(FREQ)
    self_test()
    print('PC-007506 | exact integer inertia certificate | Partial Result')
    print('geometry OK | 2 shapes, 7 edge types, 8 vertex words | frequencies OK')
    print('packed vs scalar OK | level', LEVEL, '| grid bits', K, '| slot bits', W)
    print('All energy endpoints below are in thousandths.')
    labels = []
    gaps = []
    for lo, hi, label in PROBES:
        for p in (lo, hi):
            counts, delta = solve_endpoint(p)
            radius_ok(delta)
            label_ok(counts, label)
        a, b = 3000 - hi + 2, 3000 - lo - 2
        require(0 < a < b < 3000, 'inner interval')
        gaps.append((a, b))
        labels.append(label)
        print('closed exclusion', a, b, '| mirror', 6000 - b, 6000 - a, flush = True)
    labels += [minus((10, 0), x) for x in labels[::-1]]
    gaps += [(6000 - b, 6000 - a) for a, b in gaps[::-1]]
    require(all(positive(minus(b,a)) for a,b in zip([(0,0)]+labels,labels+[(10,0)])),
            'increasing labels')
    widths = [a - b for (_, b), (a, _) in zip([(0, 0)] + gaps, gaps + [(6000, 6000)])]
    require(widths == [1332, 305, 964, 644, 964, 305, 1332], 'remaining widths')
    print('ordered labels (a+b*phi)/10', labels)
    print('complementary window lengths', widths, 'sum', sum(widths))
    controls(counts, label)
    print('PASS | 6 distinct internal gaps certified | 10 mutations rejected')


if __name__ == '__main__':
    main()
