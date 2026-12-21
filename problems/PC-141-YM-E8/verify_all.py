#!/usr/bin/env python3
"""Exact finite checks for PC-141 / YM-E8. No files, network, or external packages."""
import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit("REFUSED: run without -O or -OO")

import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
                 "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from collections import deque
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, gcd, lcm, prod


class CheckError(Exception):
    pass


def check(ok, name):
    if not ok:
        raise CheckError(name)


rejected = []


def reject(change, reason, trial):
    try:
        trial()
    except CheckError as e:
        if str(e) != reason:
            raise
        print("  REJECTED", change, "->", reason)
        rejected.append(change)
        return
    raise CheckError("mutation survived: " + change)


def sites(n):
    return list(product(*(range(u) for u in n)))


def move(x, i, n, step=1):
    y = list(x)
    y[i] = (y[i] + step) % n[i]
    return tuple(y)


def face(x, i, j, n):
    return [(x, i, 1), (move(x, i, n), j, 1),
            (move(x, j, n), i, -1), (x, j, -1)]


def boundary(x, n):
    return any(a in (0, b-1) for a, b in zip(x, n))


def geometry(n, corrupt=False):
    # The boundary BFS and first-coordinate chains used in section 3.
    root = (0,)*4
    parent = {root: None}
    queue = deque([root])
    while queue:
        x = queue.popleft()
        for i, s in product(range(4), (-1, 1)):
            if not 0 <= x[i]+s < n[i]:
                continue
            y = move(x, i, n, s)
            if boundary(y, n) and y not in parent:
                parent[y] = (x, (i, s))
                queue.append(y)
    for x in sites(n):
        if not boundary(x, n):
            parent[x] = (move(x, 0, n, -1), (0, 1))

    def path(x):
        steps = []
        while x != root:
            y, e = parent[x]
            check(not boundary(x, n) or boundary(y, n), "boundary subtree")
            steps.append(e)
            x = y
        return steps[::-1]

    def chain(steps):
        x = root
        edges = {}
        for i, s in steps:
            check(0 <= x[i]+s < n[i], "free-box path")
            y = move(x, i, n, s)
            key = (x if s == 1 else y, i)
            edges[key] = edges.get(key, 0) + s
            x = y
        return x, {k: v for k, v in edges.items() if v}

    def add(bag, e, s):
        bag[e] = bag.get(e, 0) + s

    loops = maxmoves = 0
    for x, i in product(sites(n), range(4)):
        if x[i]+1 == n[i]:
            continue
        y = move(x, i, n)
        a, b = path(x), path(y)
        walk = a + [(i, 1)] + [(j, -s) for j, s in reversed(b)]
        end, target = chain(walk)
        check(end == root, "closed walk")
        if not target:
            continue
        loops += 1
        filling = {}
        moves = 0
        for h in range(1, len(walk)):
            k = h
            while k and walk[k-1][0] > walk[k][0]:
                start = chain(walk[:k-1])[0]
                (j, sj), (i0, si) = walk[k-1:k+1]
                if sj < 0:
                    start = move(start, j, n, -1)
                if si < 0:
                    start = move(start, i0, n, -1)
                for u, axis, sign in face(start, i0, j, n):
                    add(filling, (u, axis), -sj*si*sign)
                walk[k-1], walk[k] = walk[k], walk[k-1]
                moves += 1
                k -= 1
        check(chain(walk) == (root, {}), "sorted cancellations")
        if corrupt:
            filling = {e: -v for e, v in filling.items()}
        check({e: v for e, v in filling.items() if v} == target, "signed filling")
        maxmoves = max(moves, maxmoves)
    total = sum((a-1)*prod(n)//a for a in n)
    check(loops == total-prod(n)+1, "cycle basis count")
    return loops, maxmoves


def seams(corrupt=False):
    parts = [(3, 4), (3, 3), (4, 3), (3, 4)]
    n = tuple(map(sum, parts))

    def box(x):
        return tuple(a >= p[0] for a, p in zip(x, parts))

    def shell(x):
        return any(a in (0, p[0]-1, p[0], sum(p)-1) for a, p in zip(x, parts))

    count = 0
    for x in sites(n):
        for i, j in combinations(range(4), 2):
            edges = [(v, move(v, a, n)) for v, a, _ in face(x, i, j, n)]
            if any(box(v) != box(w) for v, w in edges):
                count += 1
                for v, w in edges:
                    if box(v) == box(w):
                        check(shell(v) and shell(w) and not (corrupt and 0 in v),
                              "boundary link coverage")
    return count


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def curl(n, mode):
    k = len(n)
    rows = []
    vertices = sites(n)
    index = {x: i for i, x in enumerate(vertices)}
    for x in vertices:
        for i, j in combinations(range(k), 2):
            row = [0]*(k*len(vertices))
            if mode != "free" or (x[i]+1 < n[i] and x[j]+1 < n[j]):
                for y, a, sign in face(x, i, j, n):
                    if mode == "repeated" and y[-1] != x[-1]:
                        y = y[:-1] + (x[-1] ^ 1,)
                    row[k*index[y]+a] += sign
            rows.append(row)
    return rows


def projector(rows):
    # Fraction-free Gram-Schmidt on columns, then a shared denominator.
    orthogonal = []
    for col in zip(*rows):
        v = list(col)
        for u, norm in orthogonal:
            c = dot(u, v)
            if c:
                v = [norm*x-c*y for x, y in zip(v, u)]
                g = gcd(*v)
                if not g:
                    break
                v = [x//g for x in v]
        if any(v):
            norm = dot(v, v)
            check(all(dot(u, v) == 0 for u, _ in orthogonal), "orthogonal columns")
            orthogonal.append((v, norm))
    den = lcm(*(a for _, a in orthogonal))
    mat = [[0]*len(rows) for _ in rows]
    for u, norm in orthogonal:
        entries = [(j, a) for j, a in enumerate(u) if a]
        for j, a in entries:
            v = den//norm*a
            for k, b in entries:
                mat[j][k] += v*b
    check(sum(r[i] for i, r in enumerate(mat)) == len(orthogonal)*den, "rank trace")
    check(all(dot(row, row) == den*row[i] for i, row in enumerate(mat)),
          "projector diagonal")
    return mat, den, len(orthogonal)


def projection_case(m, mode):
    n = (2, 2, 2, m)
    a, b = curl(n, "periodic"), curl(n, mode)
    changes = sum(x != y for x, y in zip(a, b))
    p, dp, ra = projector(a)
    q, dq, rb = projector(b)
    check(ra == 3*(prod(n)-1), "periodic curl rank")
    check(rb == (17 if mode == "free" else 90), "second curl rank")
    if mode == "repeated":
        check(changes == 48, "seam face count")
    hs = Q(sum((x*dq-y*dp)**2 for r, s in zip(p, q) for x, y in zip(r, s)),
           (dp*dq)**2)
    check(0 < hs <= 2*changes, "projection cost")
    print("  curl", n, mode, "ranks", ra, rb, "changed", changes, "HS^2", hs)

    def symbol(t, keep_zero=False):
        total = Q(0)
        for k in sites(n):
            u = [4*j for j in k[:3]]
            u.append(2-2*(1, 0, -1, 0)[4*k[-1]//m])
            phase = (1, 0, -1, 0)[(4*k[-1]*t//m) % 4]
            if sum(u):
                total += Q((u[0]+u[1])*phase, sum(u))
            elif keep_zero:
                total += 1
        return total/prod(n)

    for t in range(m):
        check(symbol(t) == Q(p[0][6*t], dp), "curl symbol")
    check(symbol(0) == Q(prod(n)-1, 2*prod(n)) if m == 2 else symbol(0) > 0,
          "face variance")
    if m == 4:
        mixed_covariances(p, dp, n)
        reject("give the zero mode weight one", "curl symbol",
               lambda: check(symbol(0, True) == Q(p[0][0], dp), "curl symbol"))
        reject("ignore the long-time seams", "projection cost",
               lambda: check(hs <= 2*0, "projection cost"))


def multiply(a, b):
    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def diag(v):
    return [[x if i == j else 0 for j in range(len(v))] for i, x in enumerate(v)]


def transpose(a):
    return list(map(list, zip(*a)))


def z2_check():
    # Exact Z/2 gauge check. Size 2^3, weight 4 for positive flux, 1 for negative.
    # Coupling reductions replace 1 by 2. Brute gauge fixing and independent
    # time-link integration have different coordinates and normalization.
    n = (2, 2, 2)
    vertices = sites(n)
    directions = list(combinations(range(3), 2))
    tree = set()
    for x in vertices[1:]:
        i = next(i for i, a in enumerate(x) if a)
        tree.add((move(x, i, n), i))
    edges = [(x, i) for x in vertices for i in range(3) if (x, i) not in tree]
    bits = {e: 1 << i for i, e in enumerate(edges)}
    masks = []
    for x in vertices:
        for i, j in directions:
            masks.append(sum(bits.get((v, a), 0) for v, a, _ in face(x, i, j, n)))
    check(len(edges) == 17, "gauge fixing dimension")
    reduced = [0]
    for axes in ((), (0,), (0, 1), (0, 1, 2)):
        reduced.append(sum(1 << (3*i) for i, x in enumerate(vertices)
                           if all(j in axes or x[j] == 0 for j in range(3))))
    reduced += [(1 << len(masks))-1, 1 << 1]
    sums = [0]*len(reduced)
    # int.bit_count requires Python 3.10+.
    for state in range(1 << len(edges)):
        flux = 0
        for i, mask in enumerate(masks):
            flux |= (((state & mask).bit_count() & 1) << i)
        weight = 1 << (2*(len(masks)-flux.bit_count()))
        for i, subset in enumerate(reduced):
            sums[i] += weight << (flux & subset).bit_count()
    base, s1, s2, s4, s8, all_mod, temporal = sums
    for a, b in ((s1, s2), (s2, s4), (s4, s8)):
        check(a*a <= b*base, "directional Holder")
    check(s1**8 <= base**7*s8 < base**7*all_mod, "dissemination")

    # 2D spatial configurations modulo the eight effective site gauge changes.
    space = (2, 2)
    pts = sites(space)
    links = list(product(pts, range(2)))
    gauges = []
    for g in range(16):
        mask = 0
        for i, (x, a) in enumerate(links):
            y = move(x, a, space)
            mask |= (((g >> pts.index(x)) ^ (g >> pts.index(y))) & 1) << i
        gauges.append(mask)
    reps = sorted({min(x ^ t for t in gauges) for x in range(256)})
    check(len(reps) == 32, "slice orbits")
    faces = [sum(1 << links.index((v, a)) for v, a, _ in face(x, 0, 1, space))
             for x in pts]
    half = [1 << sum((x & f).bit_count() % 2 == 0 for f in faces) for x in reps]
    kernel = [[0]*32 for _ in reps]
    modified = [[0]*32 for _ in reps]
    for i, x in enumerate(reps):
        for j, y in enumerate(reps):
            for mask in gauges:
                d = x ^ y ^ mask
                val = half[i]*half[j]*4**(8-d.bit_count())
                kernel[i][j] += val
                modified[i][j] += val << (d & 1)
    square = multiply(kernel, kernel)
    # Orbit probability 1/32 per slice. Gauge average 1/16 per step.
    den = (32*16)**2
    check(Q(trace(square), den) == Q(base, 2**17), "gauge trace")
    check(Q(trace(multiply(modified, kernel)), den) == Q(temporal, 2**17),
          "time plaquette")
    spatial = sum(square[i][i] << ((x & faces[0]).bit_count() % 2)
                  for i, x in enumerate(reps))
    check(Q(spatial, den) == Q(s1, 2**17), "slice plaquette")
    print("  Z/2 brute states", 2**17, "slice orbits", len(reps),
          "one-face ratio", Q(s1, base))
    reject("omit gauge average", "gauge trace",
           lambda: check(Q(trace(square), 32**2) == Q(base, 2**17), "gauge trace"))
    reject("drop the modified time step", "time plaquette",
           lambda: check(Q(trace(square), den) == Q(temporal, 2**17), "time plaquette"))
    reject("reverse dissemination inequality", "dissemination",
           lambda: check(s1**8 >= base**7*all_mod, "dissemination"))


def insertions():
    eigen = [Q(1), Q(1, 2), Q(1, 3), Q(1, 5)]
    m, r = 15, 3
    size = len(eigen)
    z = sum(t**m for t in eigen)
    purity = sum(t**(2*m) for t in eigen)/z**2
    check(0 < purity <= 1/z, "purity")
    a = [[2, -1, 4, 3], [7, 1, 2, 0], [2, -5, 3, 2], [1, -3, -2, 4]]

    def power(k):
        return diag([t**k for t in eigen])

    def center(a, length):
        mu = trace(multiply(power(m-r), a))/z
        b = [[v - (mu*eigen[i]**length if i == j else 0)
              for j, v in enumerate(row)] for i, row in enumerate(a)]
        check(trace(multiply(power(m-r), b)) == 0, "thermal centering")
        return b

    def reflected(b, gap, adj=True):
        return trace(multiply(multiply(power(m-2*r-gap),
                                       transpose(b) if adj else b),
                              multiply(power(gap), b)))/z

    def spectral(b, gap):
        return sum(eigen[i]**(m-2*r-gap)*eigen[j]**gap*b[j][i]**2
                   for i, j in product(range(size), repeat=2))/z

    def diagonal(b):
        return sum(t**(m-2*r)*b[i][i]**2 for i, t in enumerate(eigen))/z

    b = center(a, r)
    for gap in range(1, m-2*r):
        c = reflected(b, gap)
        check(c == spectral(b, gap), "adjoint sum")
        check(b[0][0]**2 <= (z-1)*diagonal(b) <= (z-1)*c <= (1/purity-1)*c,
              "inserted estimate")
    sharp = diag([Q(1)] + [-t**r/(z-1) for t in eigen[1:]])
    check(center(sharp, r) == sharp, "sharp centering")
    check((z-1)*reflected(sharp, 4) == 1, "sharp coefficient")
    # Polynomial x^2 (2x^2-5x+2)^2, normalized at 1.
    weight = [4, -20, 33, -20, 4]
    check(sum(weight) == 1, "filter normalization")
    for x, y in product(eigen, repeat=2):
        v = x/y
        check(sum(w*v**i for i, w in enumerate(weight, 2)) ==
              v**2*(2*v**2-5*v+2)**2, "filter square")
    c = sum(w*reflected(b, i) for i, w in enumerate(weight, 2))
    check(c >= diagonal(b), "filter diagonal")
    two = diag([1, 3, 0, -2])
    two[0][1], two[1][0] = 4, -3
    two = center(two, r)
    check(sum(w*reflected(two, i) for i, w in enumerate(weight, 2)) ==
          diagonal(two) < reflected(two, 4), "two-way cancellation")
    # A normalized polynomial with a negative value on a transfer ratio.
    bad = [[0]*size for _ in eigen]
    bad[0][1] = 1
    reject("center by identity", "thermal centering", lambda: center(a, 0))
    reject("omit reflected adjoint", "adjoint sum",
           lambda: check(reflected(b, 2, False) == spectral(b, 2), "adjoint sum"))
    reject("halve sharp constant", "sharp coefficient",
           lambda: check((z-1)*reflected(sharp, 4)/2 >= 1, "sharp coefficient"))
    reject("use sign-changing filter", "filter diagonal",
           lambda: check(3*reflected(bad, 2)-2*reflected(bad, 3) >= diagonal(bad),
                         "filter diagonal"))
    for n in (8, 16, 32, 64):
        x = Q(1, 2**n)
        check((1+x*x)/(1+x)**2 > 1-2*x and 1/(1+x) > Q(99, 100),
              "singular insertion")
    reject("infer small singular error from purity", "purity only",
           lambda: check(1/(1+x) <= 2*x, "purity only"))
    print("  r=3, m=15, 8 reflected gaps, equality and 5-gap filter verified")


def su2_check():
    # Rational unit quaternions in the defining representation.
    def mul(q, p):
        a, b, c, d = q
        e, f, g, h = p
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)

    def inv(q):
        return (q[0], -q[1], -q[2], -q[3])

    def unit(v):
        u = dot(v, v)
        return ((1-u)/(1+u),) + tuple(2*a/(1+u) for a in v)

    def loop(links):
        u, v, w, x = links
        return mul(mul(u, v), mul(inv(w), inv(x)))

    def dist2(a, b):
        return sum((x-y)**2 for x, y in zip(a, b))

    one = (1, 0, 0, 0)
    directions = [(1, 0, 1), (0, 1, 1), (-1, 2, 0), (1, 1, -1)]
    gauges = [unit(tuple(Q(x, 3) for x in v)) for v in directions]
    for n in (16, 64, 256, 1024):
        u = [unit(tuple(Q(x, n) for x in v)) for v in directions]
        hol = loop(u)
        check(mul(hol, inv(hol)) == one and dist2(hol, one) == 2*(1-hol[0]),
              "Wilson chord")
        changed = [mul(mul(gauges[i], x), inv(gauges[j]))
                   for x, (i, j) in zip(u, ((0, 1), (1, 2), (3, 2), (0, 3)))]
        check(loop(changed) == mul(mul(gauges[0], hol), inv(gauges[0])),
              "nonabelian gauge covariance")
        first = [2*sum(sign*v[i] for sign, v in zip((1, 1, -1, -1), directions))
                 for i in range(3)]
        linear = (1,) + tuple(Q(x, n) for x in first)
        check(dist2(hol, linear)*n**4 <= 10000, "quadratic remainder")
    reject("drop inverse of third link", "holonomy orientation",
           lambda: check(loop([u[0], u[1], inv(u[2]), u[3]]) == hol,
                         "holonomy orientation"))
    print("  rational SU(2) plaquettes at four scales verified")


def scales():
    def powers(beta, speed):
        link = 2+3
        err = 2*link-Q(beta, 2)
        check(err+3 <= -1, "good-box exponent")
        check(2*3 > 4 and 2*3 > 3, "bad charts and boundary cost")
        check(4*speed+speed < Q(1, beta), "frequency error")
        check(8*speed < Q(1, 2*beta), "connected error")

    powers(28, Q(1, 500))
    reject("take b of order L^24", "good-box exponent", lambda: powers(24, Q(1, 500)))
    reject("increase separation to b^(1/400)", "connected error",
           lambda: powers(28, Q(1, 400)))
    # In the time Fourier calculation let y=exp(-w). The coefficients
    # solve (2+S)c_t - c_(t+1) - c_(t-1) = delta_(t,0).
    for y in (Q(1, 7), Q(1, 2), Q(7, 8)):
        def coef(t):
            return y**abs(t)/(1/y-y)
        for t in range(-7, 8):
            check((y+1/y)*coef(t)-coef(t+1)-coef(t-1) == int(t == 0),
                  "time Fourier recursion")
    # Angular fraction 2/3, factor 1/2, area 4*pi and radial integral 3!.
    pi2_c = Q(2, 3)*Q(1, 2)*Q(4, 8)*factorial(3)
    check(pi2_c == 1, "Maxwell coefficient")
    # Wick contractions on colors, with the disconnected pairing removed.
    for colors in (1, 3, 8, 14):
        pairings = sum(2*int(i == j) for i, j in product(range(colors), repeat=2))
        check(Q(pairings, 4)*pi2_c**2 == Q(colors, 2), "Wick factor")
    reject("keep one cross pairing", "Wick factor",
           lambda: check(Q(pairings, 8) == Q(colors, 2), "Wick factor"))
    print("  scale inequalities, time Fourier recurrence and Wick coefficient verified")



def mixed_covariances(p, den, n):
    # Gaussian integer pairs. No rounded complex DFT entries.
    def mul(a, b):
        return (a[0]*b[0]-a[1]*b[1], a[1]*b[0]+a[0]*b[1])

    def conj(x):
        return (x[0], -x[1])

    def root(k):
        return ((1, 0), (0, 1), (-1, 0), (0, -1))[k % 4]

    orientations = list(combinations(range(4), 2))
    symbols = []
    for k in sites(n)[1:]:
        v = [root(4*a//m) for a, m in zip(k, n)]
        v = [(x-1, y) for x, y in v]
        norm = sum(dot(x, x) for x in v)
        symbols.append((k, v, norm))

    cases = 0
    def cov(i, j, k, l, t, diff, wrong=False):
        val = Q(0)
        imag = Q(0)
        for freq, v, norm in symbols:
            terms = [(i, k, int(j == l)), (i, l, -int(j == k)),
                     (j, k, -int(i == l)), (j, l, int(i == k))]
            a = b = 0
            for h, g, sign in terms:
                c, d = mul(v[h], conj(v[g]))
                a += sign*c
                b += sign*d
            z = mul(root(4*freq[3]*t//n[3]), (a, b))
            if diff:
                z = mul(z, v[3] if wrong else conj(v[3]))
            val += Q(z[0], norm)
            imag += Q(z[1], norm)
        check(imag == 0, "real covariance")
        return val/prod(n)
    for aa, (i, j) in enumerate(orientations):
        for bb, (k, l) in enumerate(orientations):
            for t in range(n[3]):
                raw = Q(p[6*t+aa][bb], den)
                difference = Q(p[6*t+aa][6+bb], den)-raw
                check(raw == cov(i, j, k, l, t, False), "mixed symbol")
                check(difference == cov(i, j, k, l, t, True), "second derivative slot")
                cases += 2
    print("  mixed-orientation and forward-difference tests", cases)
    reject("differentiate wrong argument", "second derivative slot",
           lambda: check(cov(0, 1, 0, 1, 1, True, True) ==
                         Q(p[6][6]-p[6][0], den), "second derivative slot"))


def wick_checks():
    # Exact Gaussian moments with nonidentical variances, computed by contractions.
    from functools import lru_cache
    from math import comb
    a = [[4, -1, 1], [-1, 3, 1], [1, 1, 5]]

    @lru_cache(None)
    def moment(slots, cross_only):
        if not slots:
            return 1
        x = slots[0]
        return sum(a[x][y]*moment(slots[1:i]+slots[i+1:], cross_only)
                   for i, y in enumerate(slots[1:], 1) if not cross_only or x != y)

    def terms(i, n, sign=-1):
        for r in range(n//2 + 1):
            pairs = comb(n, 2*r)*factorial(2*r)//(2**r*factorial(r))
            yield (i,)*(n-2*r), pairs*(sign*a[i][i])**r

    def normal(degrees, sign=-1):
        return sum(prod(coef for _, coef in entries) *
                   moment(sum((x for x, _ in entries), ()), False)
                   for entries in product(*(terms(i, n, sign)
                                            for i, n in enumerate(degrees))))

    cases = 0
    for counts in product(range(5), repeat=3):
        slots = sum(((i,)*n for i, n in enumerate(counts)), ())
        check(normal(counts) == moment(slots, True), "within-word subtraction")
        cases += 1
    reject("add local self-pairings", "within-word subtraction",
           lambda: check(normal((2, 2), 1) == 2*a[0][1]**2, "within-word subtraction"))
    print("  three-word Wick identities", cases)

    # Integrating a Laurent polynomial at a separated time in either direction.
    poly = {-3: 7, -2: 3, 1: -5, 4: 8}
    for y in (Q(1, 3), Q(4, 7), Q(11, 12)):
        for t in (-19, -5, 5, 19):
            actual = sum(w*y**abs(t+d) for d, w in poly.items())
            formula = y**abs(t)*sum(w*y**(d if t > 0 else -d) for d, w in poly.items())
            check(actual == formula, "Laurent substitution")
    reject("use positive separation at negative time", "Laurent substitution",
           lambda: check(sum(w*y**abs(-5+d) for d, w in poly.items()) ==
                         sum(w*y**(5+d) for d, w in poly.items()), "Laurent substitution"))


def main():
    print("PC-141 YM-E8 | exact finite checks | one thread")
    loops, moves = geometry((3, 4, 3, 4))
    count = seams()
    print("  fundamental loops", loops, "max face moves", moves, "crossing faces", count)
    reject("reverse filling orientation", "signed filling",
           lambda: geometry((3, 3, 3, 3), True))
    reject("release boundary links", "boundary link coverage", lambda: seams(True))
    su2_check()
    projection_case(2, "free")
    projection_case(4, "repeated")
    z2_check()
    insertions()
    scales()
    wick_checks()
    check(len(rejected) == len(set(rejected)) == 19, "control count")
    print("PASS all finite checks and", len(rejected), "failing negative controls")
    print("Analytic estimates and continuum claims are outside this finite checker.")


if __name__ == "__main__":
    main()
