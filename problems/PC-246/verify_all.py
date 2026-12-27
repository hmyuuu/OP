#!/usr/bin/env python3
"""Finite exact checks for the hidden-subspace Forrelation proof. Python 3.10+."""
import os
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__:
    raise SystemExit("Run without -O or -OO")


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def negative(label, fn):
    try:
        fn()
    except ArithmeticError as exc:
        check(str(exc) == label, "wrong negative control failure")
        print("Negative control rejected:", label)
        return
    raise ArithmeticError("negative control passed: " + label)


def dot(x, y):
    return (x & y).bit_count() & 1


def chi(t):
    return 1 - 2 * (t & 1)


def span(basis):
    out = [0]
    for b in basis:
        out += [b ^ v for v in out]
    return out


def independent(rows):
    pivots = {}
    out = []
    for row in rows:
        v = row
        while v:
            j = v.bit_length()
            if j not in pivots:
                pivots[j] = v
                out.append(row)
                break
            v ^= pivots[j]
    return out


def wt(values):
    """Unnormalized Walsh transform."""
    a = list(values)
    j = 1
    while j < len(a):
        for i in range(0, len(a), 2*j):
            for k in range(i, i+j):
                a[k], a[k+j] = a[k]+a[k+j], a[k]-a[k+j]
        j *= 2
    return a


def phi(f, g, M):
    return F(sum(z*b for z, b in zip(wt(f), g)), M**3)


def geometries():
    """All 35 choices K, all six isomorphisms and four functionals, m=2."""
    space = range(16)
    spaces = sorted({tuple(sorted(span((a, b))))
                     for a, b in combinations(range(1, 16), 2)})
    check(len(spaces) == 35, "Grassmannian size")
    for K in spaces:
        a = independent(K)
        W = [v for v in space if not any(dot(v, z) for z in a)]
        reps = [min(x ^ z for z in K) for x in space]
        signs = sorted(set(reps))
        for b in product(W[1:], repeat=2):
            if b[0] == b[1]:
                continue
            for lam in range(4):
                rows = tuple((x, y, dot(i, lam))
                             for i, (x, y) in enumerate(zip(span(a), span(b))))
                f_lab = [signs.index(z) for z in reps]
                g_lab = []
                for y in space:
                    hits = [u for u, r in enumerate(signs)
                            if all(dot(d, y) == (dot(e, r) ^ t)
                                   for d, e, t in rows)]
                    check(len(hits) == 1, "matching partition")
                    g_lab.append(hits[0])
                yield rows, f_lab, g_lab, signs


def make_pair(geom, h):
    rows, fl, gl, reps = geom
    by_a = {a: (b, c) for a, b, c in rows}
    f, g = [], []
    for x, u in enumerate(fl):
        r = reps[u]
        b, c = by_a[x ^ r]
        f.append(chi((h >> u) ^ dot(b, r) ^ c))
    for y, u in enumerate(gl):
        g.append(chi((h >> u) ^ dot(y, reps[u])))
    return f, g


def check_transform(geoms):
    unique = set()
    for geom in geoms:
        rows, fl, gl, _ = geom
        for h in range(16):
            f, g = make_pair(geom, h)
            check(wt(f) == [4*v for v in g], "dual transform")
            unique.add(tuple(f))
            for a, b, c in rows:
                for x in range(16):
                    check(f[x ^ a]*f[x] == chi(dot(b, x) ^ c), "first ratio")
                    check(g[x ^ b]*g[x] == chi(dot(a, x) ^ c), "second ratio")
            for x in range(16):
                for y in range(16):
                    if fl[x] == gl[y]:
                        check(f[x]*g[y] == chi(dot(x, y)), "match sign")
    print("Duality and ratios:", len(geoms), "geometries,", len(geoms)*16,
          "pairs,", len(unique), "distinct first functions")
    return sorted(unique)


def derivatives(f):
    return [wt([v*f[x ^ d] for x, v in enumerate(f)]) for d in range(len(f))]


def bell_and_encode(f):
    """Compute the full support, extract an isotropic subspace and decode it."""
    N = len(f)
    n = N.bit_length()-1
    m = n//2
    R = derivatives(f)
    # Unconditional mass of (d,e) is R[d][e]^2/N^3 with integer R here.
    sample = [k*k for row in R for k in row]
    check(sum(sample) == N**3, "sample normalization")
    fourier = wt(sample)
    exact = []
    equations = independent(i for i, w in enumerate(sample) if w)
    for a, row in enumerate(R):
        for b, val in enumerate(row):
            s = a + N*b
            check(fourier[s] == N*val*val, "Bell sign mean")
            survives = all(dot(s, eq) == 0 for eq in equations)
            check(survives == (abs(val) == N), "full support solution")
            if survives:
                exact.append(s)
    vec = independent(exact)
    chosen = []

    def form(x, y):
        return dot(x // N, y % N)

    while vec:
        s = vec.pop()
        chosen.append(s)
        t = next((v for v in vec if form(s, v)), None)
        if t is not None:
            vec.remove(t)
            vec = [v ^ (s if form(t, v) else 0) ^ (t if form(s, v) else 0)
                   for v in vec]
    check(len(chosen) >= m, "isotropic dimension")
    graph = {v % N: v // N for v in span(chosen[:m])}
    check(len(graph) == 2**m, "injective projection")
    check(all(not dot(a, b) for a in graph for b in graph.values()), "isotropy")

    def lifts(A, B):
        basis = independent(A + [x for x in range(N)
                                 if all(not dot(x, b) for b in B)])
        return basis[len(A):len(A)+m-len(A)+1]

    A, B, blocks = [], [], []
    for i in range(m):
        options = span(lifts(A, B))
        k = next(j for j in range(1, len(options)) if options[j] in graph)
        blocks.append((m-i+1, k))
        A.append(options[k])
        B.append(graph[options[k]])
    check(sum(bits for bits, k in blocks) == m*(m+3)//2, "proof length")
    A, B, C = [], [], []
    for i, (bits, k) in enumerate(blocks):
        options = span(lifts(A, B))
        check(len(options) == 2**bits and k != 0, "block decoding")
        a = options[k]
        candidates = set()
        for z in range(N):
            val = f[z]*f[z ^ a]
            b = sum(1 << j for j in range(n)
                    if f[z ^ (1 << j)] * f[z ^ (1 << j) ^ a] != val)
            candidates.add((b, (val == -1) ^ dot(z, b)))
        check(len(candidates) == 1, "decoder anchors")
        b, c = candidates.pop()
        check(b == graph[a], "decoder partner")
        A.append(a)
        B.append(b)
        C.append(c)
    for i, (a, b) in enumerate(zip(span(A), span(B))):
        c = sum(t for j, t in enumerate(C) if (i >> j) & 1)
        check(R[a][b] == N*chi(c), "sign linearity")
    return len(exact)


def check_sampling(unique):
    sizes = Counter(bell_and_encode(f) for f in unique)
    check(sizes == {16: len(unique)}, "extra symmetries at m=2")
    # Cubic quotient phase has no extra linear derivatives.
    space = range(64)
    f = [chi(dot(x & 7, x >> 3) ^ ((x >> 3) == 7)) for x in space]
    check(bell_and_encode(f) == 8, "separated graph")
    R = derivatives(f)
    check(max(abs(v) for row in R[8:] for v in row) == 32, "separation equality")
    bad = 0
    for x, y in product(space, repeat=2):
        count = sum(dot(a, y) == dot(a, x >> 3) for a in range(8))
        check(count == (8 if y % 8 == x >> 3 else 4), "nonmatch halves")
        bad += count == 4
    print("Sampling and compressed decoding:", len(unique),
          "extra-symmetry tables, 1 separated cubic table,", bad, "nonmatches")


def check_score():
    ncases = 0
    witness = False
    for f, g in product(product((-1, 1), repeat=4), repeat=2):
        correlation = phi(f, g, 2)
        for a, d in product(range(1, 4), repeat=2):
            if a == d:
                continue
            dual = {(dot(a, y), dot(d, y)): y for y in range(4)}
            A = [[F(sum(f[(a*u) ^ (d*v)]*chi(s*u) for u in range(2)), 2)
                  for s in range(2)] for v in range(2)]
            B = [[F(sum(g[dual[s, w]]*chi(v*w) for w in range(2)), 2)
                  for s in range(2)] for v in range(2)]
            check(sum(A[v][s]*B[v][s] for v, s in product(range(2), repeat=2))
                  == 2*correlation, "row identity")
            for choice in product(range(2), repeat=2):
                U = sum(A[v][s]*B[v][s] for v, s in enumerate(choice))/2
                T = sum(A[v][s]**2 for v, s in enumerate(choice))/2
                check((correlation-U)**2 <= 1-T, "discarded mass")
                xsum, ysum = 0, 0
                for v, u, r, w in product(range(2), repeat=4):
                    s = choice[v]
                    left = f[a*u ^ d*v]*chi(u*s)
                    xsum += left*g[dual[s, w]]*chi(v*w)
                    ysum += left*f[a*r ^ d*v]*chi(r*s)
                check(16*U == xsum and 16*T == ysum, "sample expectation")
                for gap in (F(1, 8), F(1, 2), F(1), F(2)):
                    check(U-(1-T)/gap <= correlation+gap/4, "penalty")
                witness |= U > correlation+F(1, 4)
                ncases += 1
    print("Arbitrary m=1 table pairs, bases and row choices:", ncases)
    negative("unpenalized score bound", lambda: check(not witness, "unpenalized score bound"))


def masked_levels(geoms):
    """m=2 mask identities, plus a separated m=3 exact-level example."""
    changed = 0
    for geom in geoms:
        rows, fl, gl, reps = geom
        d1, d2 = rows[1][0], rows[2][0]
        f, dual = make_pair(geom, 0)
        def mask(y):
            return chi(dot(d1, y)*dot(d2, y))
        g = [mask(y)*v for y, v in enumerate(dual)]
        check(phi(f, g, 4) == F(1, 2), "positive half level")
        for a, b, c in rows:
            check(all(g[y]*g[y ^ b] == chi(dot(a, y) ^ c) for y in range(16)),
                  "masked same-side ratio")
        for saved in range(4):
            plus = saved if mask(gl.index(saved)) == 1 else (saved+1) % 4
            neg = [v if gl[y] == plus else -v for y, v in enumerate(dual)]
            check(all(g[y] == neg[y] for y in range(16) if gl[y] == saved),
                  "saved mask label")
            check(phi(f, neg, 4) == -F(1, 2), "negative half level")
            changed += 1
    f = [chi(dot(x & 7, x >> 3) ^ ((x >> 3) == 7)) for x in range(64)]
    g = [(v//8)*chi(dot(y, 1)*dot(y, 2)) for y, v in enumerate(wt(f))]
    check(phi(f, g, 8) == F(1, 2) and phi(f, [-v for v in g], 8) == -F(1, 2),
          "separated exact levels")
    print("Exact half levels:", changed, "protected-label comparisons and a separated pair")


def binomial_ge(n, k, p):
    a, b = p.as_integer_ratio()
    return F(sum(comb(n, i)*a**i*(b-a)**(n-i) for i in range(k, n+1)), b**n)


def check_hashes():
    count = 0
    for m in range(1, 4):
        n = 2*m
        M = 1 << m
        values = range(M*M)
        images = []
        for seed in range(1 << (3*m)):
            rows = [sum(((seed >> (i-j+n-1)) & 1) << j for j in range(n))
                    for i in range(m+1)]
            images.append([sum(dot(x, v) << i for i, v in enumerate(rows))
                           for x in values])
        for d in range(1, M*M):
            check(Counter(im[d] for im in images) ==
                  {t: len(images)//(2*M) for t in range(2*M)}, "Toeplitz uniformity")
        # Conditional on each hit, use the exact uniform-solution weight.
        for y in range(M):
            weighted = sum(F(1, im[:M].count(im[y])) for im in images)
            check(weighted/(2*M*len(images)) >= F(3, 8*M), "weighted sampler")
        for a in range(M):
            hits = sum(len(set(im[a*M:(a+1)*M])) for im in images)
            check(F(hits, len(images)*2*M) >= F(3, 8), "coset hash lower")
        count += len(images)
    inner_good = binomial_ge(256, 80, F(3, 8))
    inner_bad = binomial_ge(256, 80, F(1, 4)+F(3, 4)**24)
    outer_good = binomial_ge(128, 40, F(147, 400))
    outer_bad = binomial_ge(128, 40, F(53, 200))
    check(inner_good >= F(49, 50) and inner_bad <= F(1, 50), "inner tails")
    check(outer_good >= F(3, 4) and outer_bad <= F(1, 4), "outer tails")
    check(F(63, 64)*F(3, 4) > F(2, 3), "four-message completeness")
    print("Toeplitz matrices:", count, "| exact binomial probabilities floored to ppm:",
          *(int(p*10**6) for p in (inner_good, inner_bad, outer_good, outer_bad)))
    half_good = binomial_ge(128, 26, F(441, 1600))
    half_bad = binomial_ge(128, 26, F(57, 400))
    check(half_good >= F(3, 4) and half_bad <= F(1, 4), "half-level tails")
    print("Exact half-level outer bounds floored to ppm:",
          int(10**6*half_good), int(10**6*half_bad))
    negative("insufficient outer threshold",
             lambda: check(binomial_ge(128, 10, F(57, 400)) <= F(1, 4),
                           "insufficient outer threshold"))


def query(i, state):
    # Fixed deterministic adaptive procedure with two tagged address spaces.
    return (i ^ (state >> 5)) & 1, (i*i + (state >> 1) + 3*i) & 15


def step(i, state, bit):
    return (17*state + 11*i + 37*bit + 3) % 251


def record(geom, tape, length=14):
    rows, fl, gl, _ = geom
    labels = (fl, gl)
    base = make_pair(geom, 0)
    table = {a: (b, c) for a, b, c in rows}
    inverse = {b: a for a, b, c in rows}
    same, cross, path, known = [], [], [], {}
    A, cross_basis, ranks = [], [], []
    state = 17
    for i in range(length):
        side, x = query(i, state)
        u = labels[side][x]
        for j, (other, z, _) in enumerate(path):
            if labels[other][z] != u:
                continue
            if side == other:
                a = inverse[x ^ z] if side else (x ^ z)
                if a not in span(A):
                    b, c = table[a]
                    A.append(a)
                    same.append((i, j, a if side else b, c))
            else:
                left, right = (z, x) if side else (x, z)
                vector = left + 16*right + 256
                if vector not in span(cross_basis):
                    cross_basis.append(vector)
                    cross.append((i, j))
                # Dot products with a basis of W encode the quotient V/K.
                ranks.append(4 + dot(left, rows[1][1]) + 2*dot(left, rows[2][1]))
        if u not in known:
            known[u] = chi(tape >> len(known)) * base[side][x]
        value = known[u]*base[side][x]
        path.append((side, x, value))
        state = step(i, state, value < 0)
    return (tuple(same), tuple(cross)), path, len(independent(ranks))


def replay(rec, tape, length):
    """Deliberately no geometry or label argument."""
    pairs, cross = rec
    updates = {(i, j): (other, c) for i, j, other, c in pairs}
    A, B, C, cross_basis, path = [], [], [], [], []
    state, fresh = 17, 0
    for i in range(length):
        side, x = query(i, state)
        candidates = set()
        for j, (other, z, value) in enumerate(path):
            if side == other:
                if (i, j) in updates:
                    partner, c = updates[i, j]
                    a, b = (partner, x ^ z) if side else (x ^ z, partner)
                    A.append(a)
                    B.append(b)
                    C.append(c)
                    check(all(not dot(a0, b0) for a0 in A for b0 in B), "record orthogonality")
                source = span(B if side else A)
                if x ^ z in source:
                    k = source.index(x ^ z)
                    vec = span(A if side else B)[k]
                    bit = sum(c for l, c in enumerate(C) if (k >> l) & 1)
                    candidates.add(value*chi(dot(vec, z) ^ bit))
            else:
                left, right = (z, x) if side else (x, z)
                vector = left + 16*right + 256
                if (i, j) in cross:
                    check(vector not in span(cross_basis), "cross independence")
                    cross_basis.append(vector)
                if vector in span(cross_basis):
                    candidates.add(value*chi(dot(left, right)))
        check(len(candidates) <= 1, "replay consistency")
        if candidates:
            value = candidates.pop()
        else:
            value = chi(tape >> fresh)
            fresh += 1
        path.append((side, x, value))
        state = step(i, state, value < 0)
    return path


def check_records(geoms):
    counts = Counter()
    max_cross = 0
    for tape in range(16):
        for geom in geoms:
            rec, path, rank = record(geom, tape)
            check(replay(rec, tape, len(path)) == path, "adaptive replay")
            max_cross = max(max_cross, len(rec[1]))
            if rank >= 2:
                counts[tape, rec] += 1
    check(len(counts) > 0, "rank test exercised")
    for (_, rec), multiplicity in counts.items():
        t = len(rec[0])
        bound = gaussian(4-2*t, 2-t) * 2**(2-t)
        check(multiplicity <= bound, "fixed record count")
    check(max_cross <= 7, "ambient cross rank")
    print("Adaptive replay:", 16*len(geoms), "paths,", len(counts),
          "distinct rank-at-least-two tape/record pairs, max cross rank", max_cross)


def check_coupling(geoms):
    # Fix one already exposed coset bit. E consists of labels 0 and 1.
    total, collision_free = 0, 0
    for geom in geoms:
        labs = geom[1:3]
        for fixed in range(2):
            destinations = []
            for h in range(fixed, 16, 2):
                yes = make_pair(geom, h)
                first, executed = {}, []
                state = 7
                conflict = False
                for i in range(6):
                    side, x = query(i, state)
                    u = labs[side][x]
                    if u >= 2 and u in first and first[u] != side:
                        conflict = True
                        break
                    first.setdefault(u, side)
                    executed.append((side, x))
                    state = step(i, state, yes[side][x] < 0)
                h2 = h
                for u, side in first.items():
                    if u >= 2 and side:
                        h2 ^= 1 << u
                destinations.append(h2)
                no = make_pair(geom, h2)
                for y, u in enumerate(labs[1]):
                    if u >= 2:
                        no[1][y] *= -1
                check(phi(no[0], no[1], 4) == 0, "padded comparison level")
                check(all(yes[s][x] == no[s][x] for s, x in executed), "coupled prefix")
                total += 1
                collision_free += not conflict
            check(sorted(destinations) == list(range(fixed, 16, 2)), "fair conditional completion")
    check(0 < collision_free < total, "both coupling outcomes")
    print("Comparison coupling:", total, "completions,", collision_free,
          "fully coupled runs; conditional sign maps are permutations")


def gaussian(n, k):
    numerator = prod((1 << n)-(1 << j) for j in range(k))
    denominator = prod((1 << k)-(1 << j) for j in range(k))
    q, r = divmod(numerator, denominator)
    check(r == 0, "Gaussian integrality")
    return q


def check_thresholds():
    check(F(3, 8) - F(5, 16) >= F(1, 20) and
          F(5, 16) - F(1, 4) - F(3, 4)**24 >= F(1, 20), "inner margin")
    count = 0
    for a in range(1, 65):
        for b in range(a):
            u, v = F(a, 64), F(b, 64)
            delta = 2*(u-v)
            tau = F(1)
            while tau > delta/4:
                tau /= 2
            theta = tau*delta/8
            check(delta/8 < tau <= delta/4, "dyadic rounding")
            plus = tau*u*(1-tau/2)-theta
            minus = tau*v+theta
            check(0 < minus < plus < 1 and plus-minus >= theta, "outer margin")
            count += 1
    print("Threshold checks:", count, "dyadic level pairs")


def check_bounds():
    cases = 0
    for m in range(1, 49):
        inv = prod((1 << m)-(1 << j) for j in range(m))
        check(4*inv >= 2**(m*m), "invertibility constant")
        for t in range(m+1):
            numer = gaussian(2*m-2*t, m-t)
            denom = gaussian(2*m, m)
            check((numer << (2*m*t-t*t)) <= 4*denom, "geometry bound")
            partners = sum(2*m-j+1 for j in range(1, t+1))
            power = partners - 2*m*t+t*t - t*(m+1) - (m-t)*m
            check(power == -m*m + t*(t-1)//2, "record exponent")
            check(2*power <= -m*(m+1), "leading coefficient")
            # Exact count upper bound for compatible records of projected rank m.
            check((numer << (partners+m-t + m*(m+1)//2)) <=
                  16*denom*inv*(1 << m), "record probability bound")
            if m >= 3:
                check(2*(power+m-t) <= -m*(m+1), "rank m-1 bound")
                r = (m+2)//2
                adjusted = power + (m-r)*(m-t)
                check(2*adjusted <= -m*(m+1), "reduced rank bound")
                check((1 << (r-2)) <= (1 << (m-3)), "protected size")
            cases += 1
    m = 4096
    q = m**2
    T = 72*(m*m+4)  # delta = 1/3
    Q = q*T
    check(8*Q <= 1 << m and (1 << m)//64 >= 4*m+5, "finite size assumptions")
    lower = (m*(m+1)//2 - (4*m+1)*(Q*Q).bit_length()
             - (32*(m+1)-1).bit_length())
    check(lower > 0, "nonvacuous finite bound")
    print("Geometry and record bounds:", cases, "parameter pairs")
    print("Certified integer lower bound at m=4096, q=m^2, gap=1/3:", lower, "bits")


def main():
    geoms = list(geometries())
    check(len(geoms) == 840, "geometry count")
    check_sampling(check_transform(geoms))
    check_score()
    check_hashes()
    masked_levels(geoms)
    check_records(geoms)
    check_coupling(geoms)
    check_thresholds()
    check_bounds()
    print("PASS: exact finite checks completed; the general theorems require the proof.")


if __name__ == "__main__":
    main()
