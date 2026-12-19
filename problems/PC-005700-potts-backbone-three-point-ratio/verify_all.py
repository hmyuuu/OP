#!/usr/bin/env python3
"""Exact graph and analytic checks for PC-5700. Standard library only."""
import os
import sys
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__:
    raise SystemExit("Refusing optimized execution")
from fractions import Fraction
from itertools import combinations, product
from collections import defaultdict


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def negative(test, name):
    try:
        require(test, name)
    except ArithmeticError:
        print("REJECTED as intended |", name)
    else:
        raise ArithmeticError("Negative control accepted: " + name)


# A pair (a,b) denotes a + b sqrt(2).
one = (1, 0)
zero = (0, 0)


def add(x, y):
    return (x[0]+y[0], x[1]+y[1])


def mul(x, y):
    return (x[0]*y[0]+2*x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def times(*args):
    acc = one
    for x in args:
        acc = mul(acc, x)
    return acc


def power(x, k):
    return times(*([x]*k))


def components(n, edges):
    labels = list(range(n))
    for u, v in edges:
        a, b = labels[u], labels[v]
        if a != b:
            labels = [a if x == b else x for x in labels]
    return labels


def joined(labels, group):
    return len({labels[v] for v in group}) == 1


def delete_tests(n, edges):
    base = components(n, edges)
    variants = [components(n, edges[:i]+edges[i+1:]) for i in range(len(edges))]
    bridges = [i for i, (u, v) in enumerate(edges) if variants[i][u] != variants[i][v]]
    core = components(n, [e for i, e in enumerate(edges) if i not in bridges])
    for u, v in combinations(range(n), 2):
        safe = base[u] == base[v] and all(c[u] == c[v] for c in variants)
        require(safe == (core[u] == core[v]), "simultaneous bridge deletion")
    return base, core, bridges, variants


def displacement(u, v):
    return ((v % 3)-(u % 3), (v // 3)-(u // 3))


def diameter(points):
    return max(max(col) - min(col) for col in zip(*points))


def trace_bridge(edges, index, split):
    # Polygonal thickening by 1/4 in the max norm. Work on a grid of step 1/4.
    ends = edges[index]
    boundary = set()
    def center(u):
        return 4*(u % 3), 4*(u // 3)
    def strip(u, v):
        a, b = center(u)
        c, d = center(v)
        return product(range(min(a,c)-1, max(a,c)+1),
                       range(min(b,d)-1, max(b,d)+1))
    cells = set()
    for u, v in edges:
        if split[u] in (split[ends[0]], split[ends[1]]):
            cells.update(strip(u, v))
    for x, y in cells:
        sq = [(x,y), (x+1,y), (x+1,y+1), (x,y+1), (x,y)]
        for a, b in zip(sq, sq[1:]):
            if (b, a) in boundary:
                boundary.remove((b, a))
            else:
                boundary.add((a, b))
    succ = dict(boundary)
    require(len(succ) == len(boundary), "non-simple polygonal boundary")
    x, y = center(ends[0])
    dx, dy = displacement(*ends)
    a = x + 2*dx + dy, y + 2*dy - dx
    b = x + 2*dx - dy, y + 2*dy + dx
    bound = min(diameter([center(i) for i in range(9) if split[i] == split[u]])
                for u in ends)
    for start, end in ((a, b), (b, a)):
        path = [start]
        while path[-1] != end and len(path) <= len(succ):
            path.append(succ[path[-1]])
        require(path[-1] == end, "bridge sides on different loops")
        require(diameter(path) + 4 >= bound, "short contour at macroscopic bridge")


def grid_checks():
    grid = [(u, v) for u, v in combinations(range(9), 2)
            if sum(map(abs, displacement(u, v))) == 1]
    deg = [sum(u in edge for edge in grid) for u in range(9)]
    # h=exp(2Jc), v=exp(4Jc)-1. Use boundary-adjusted D_i, zero Ising field.
    h, v = (1, 1), (2, 2)
    require(power(h, 2) == add(one, v), "coupling")
    p0, pb = (2, -1), (-2, 2)
    require(add(p0, mul(add(one, (-2, 1)), p0)) == pb, "sprinkling")
    direct = defaultdict(lambda: zero)
    for occ in range(1 << 9):
        vac_power = sum(deg[i] for i in range(9) if not (occ >> i & 1))
        allow = sum(1 << j for j, (a,b) in enumerate(grid)
                    if (occ >> a & 1) and (occ >> b & 1))
        # Ising weight h^(number of equal-spin pairs) differs by a constant
        # from h^(sum vacant degrees + twice the number of ++ pairs).
        diff = sum(((occ >> a) ^ (occ >> b)) & 1 for a,b in grid)
        require(vac_power + 2*bin(allow).count("1") == 2*len(grid)-diff,
                "zero-field reduction")
        mask = allow
        w = power(h, vac_power)
        while True:
            direct[mask] = add(direct[mask], mul(w, power(v, bin(mask).count("1"))))
            if not mask:
                break
            mask = (mask - 1) & allow
    groups = [(0, 2), (0, 8), (2, 8), (0, 2, 8)]
    sums = [[[zero]*4 for _ in range(2)] for _ in range(2)]
    total_bridges = 0
    for mask in range(1 << len(grid)):
        edges = [e for j, e in enumerate(grid) if mask >> j & 1]
        base, core, bridges, variants = delete_tests(9, edges)
        total_bridges += len(bridges)
        for j in bridges:
            trace_bridge(edges, j, variants[j])
        used = {u for e in edges for u in e}
        w1 = times(power(v, len(edges)), *(add(one, power(h, deg[i]))
                                         for i in range(9) if i not in used))
        require(w1 == direct[mask], "occupation sum")
        w4 = (2**len(edges)*4**len(set(base)), 0)
        for model, w in enumerate((w1, w4)):
            for j, labels in enumerate((base, core)):
                for i, group in enumerate(groups):
                    if joined(labels, group):
                        sums[model][j][i] = add(sums[model][j][i], w)
    print("PASS | 512 occupations, 4096 square-grid bond sets,",
          total_bridges, "bridge contours")
    for name, (f, b) in zip(("dilute Q=1", "FK Q=4"), sums):
        require(all(w != zero for w in f+b), "empty event")
        print(name, "| FK weights", f, "| BB weights", b)
        negative(times(b[3], b[3], *f[:3]) == times(f[3], f[3], *b[:3]),
                 name + " exact finite-size equality on the 3x3 grid")


def circuit_checks():
    # Two open square circuits with marked centers. All spoke and link choices.
    fixed = [(i+j, i+(j+1)%4) for i in (0, 4) for j in range(4)]
    checked = 0
    for bits in product((0, 1), repeat=12):
        spokes = [(8+i//4, i) for i in range(8) if bits[i]]
        links = [(i, 4+i) for i in range(4) if bits[8+i]]
        f, b, _, _ = delete_tests(10, fixed + spokes + links)
        counts = [sum(bits[k:k+4]) for k in (0, 4, 8)]
        for j, labels in enumerate((f, b), 1):
            require((labels[8] == labels[9]) == (min(counts) >= j), "circuit gluing")
            require((labels[0] == labels[4]) == (len(links) >= j), "sealed interiors")
        checked += 1
    print("PASS |", checked, "circuit configurations, one- and two-edge connectivity")
    f, b, _, _ = delete_tests(8, fixed + [(0, 4)])
    negative(f[0] == f[4] and b[0] == b[4],
             "minimum degree two makes two linked cycles bridge-free")


def tree_checks():
    # Connected vertex sets in the region tree. An edge separates two sets
    # precisely when they are confined to opposite sides of that edge.
    n = 6
    count = 0
    for parents in product(*(range(i) for i in range(1, n))):
        edges = list(enumerate(parents, 1))
        parts = [components(n, edges[:i]+edges[i+1:]) for i in range(n-1)]
        sub = []
        for mask in range(1, 1 << n):
            s = {i for i in range(n) if mask >> i & 1}
            if sum(u in s and v in s for u, v in edges) == len(s)-1:
                sub.append(s)
        conflicts = {(i, j): any({p[v] for v in sub[i]}.isdisjoint(p[v] for v in sub[j])
                                 for p in parts)
                     for i,j in combinations(range(len(sub)), 2)}
        for i,j,k in combinations(range(len(sub)), 3):
            sep = conflicts[i,j] or conflicts[i,k] or conflicts[j,k]
            require(bool(sub[i] & sub[j] & sub[k]) != sep, "tree separation")
            count += 1
    print("PASS |", count, "triples of subtrees on 120 rooted trees")


def normalization_checks():
    values = [Fraction(1, 31), Fraction(2, 7), Fraction(5, 6), Fraction(1)]
    for a, b, c in product(values, repeat=3):
        require((a*b*c)**2 == (a*b)*(b*c)*(a*c), "local cancellation")
    negative(Fraction(1, 2)**2 == Fraction(1, 2)**3,
             "one common random gate preserves the ratio")
    print("PASS | 64 exact choices of local factors")



def check_integrand():
    # Laurent coefficients in X=exp(y/2), Y=exp((g-1)y).
    # a=X+X^-1=2A, b=Y+Y^-1=2B. Check twice the numerator in (16).
    source = defaultdict(int)
    for w, (i, j) in zip((6, 2, -3, -3, -3, 1),
                         ((1, 0), (3, 0), (2, 1), (2, -1), (0, 1), (0, 3))):
        source[i, j] += w
        source[-i, -j] += w
    diff = [(1, 0, 1), (-1, 0, 1), (0, 1, -1), (0, -1, -1)]
    linear = [(1, 0, 2), (-1, 0, 2), (0, 1, 1), (0, -1, 1)]
    factored = defaultdict(int)
    for t in product(diff, diff, linear):
        i, j, w = zip(*t)
        factored[sum(i), sum(j)] += w[0]*w[1]*w[2]
    require(all(source[key] == factored[key] for key in set(source) | set(factored)),
            "hyperbolic factorization")
    print("PASS | exact Laurent factorization for every g")


def log_ratio_interval(u, v):
    """Outward bounds for log(R^2/2) on the proposed CLE branch g=u/v."""
    require(v <= u and 2*u <= 3*v, "simple CLE branch")
    weights = (6, 2, -3, -3, -3, 1)
    # Absolute values of the cosh frequencies, scaled by 2v
    freqs = (v, 3*v, 2*u, 4*v-2*u, 2*(u-v), 6*(u-v))
    require(max(freqs) <= 3*v, "frequency bound")
    def moment(k):
        return sum(w*z**(2*k) for w, z in zip(weights, freqs))
    require(moment(0) == moment(1) == 0, "constant/quadratic cancellation")
    if 2*u == 3*v:
        require(all(sum(w for w, z in zip(weights, freqs) if z == a) == 0
                    for a in set(freqs)), "endpoint cancellation")
        return (Fraction(0), Fraction(0))
    N, K, scale = 2048, 48, 10**22
    # For j=m+n+1 the scaled decay rates form an arithmetic progression.
    counts = defaultdict(int)
    for j in range(1, N+1):
        base = 2*(u + (2*j-1)*v)
        if u == v:
            counts[base] += j
        else:
            for a in range(base, base+4*(u-v)*j, 4*(u-v)):
                counts[a] += 1
    require(sum(counts.values()) == N*(N+1)//2, "decay-rate multiplicities")
    numerators = [-scale*moment(k) for k in range(2, K+1)]
    integer_sum = 0
    for a, mult in counts.items():
        power_a = a*a
        for k, numerator in enumerate(numerators, 2):
            power_a *= a*a
            integer_sum += (mult*numerator)//(k*power_a)
    q = Fraction(9, 16)
    tail = (18*q**2 / (4*(1-q)*N*N)
            + 36*q**(K+1) / ((K+1)*(1-q)))
    return (Fraction(integer_sum, scale)-tail,
            Fraction(integer_sum+len(counts)*(K-1), scale)+tail)


def log_bounds(y):
    """Bounds by the odd series for 2 atanh((y-1)/(y+1))."""
    z = (y-1)/(y+1)
    require(abs(z) < 1, "log domain")
    s = sum(2*z**i/i for i in range(1, 26, 2))
    e = 2*abs(z)**27/(27*(1-z*z))
    return s-e, s+e


def value_checks():
    for u, v in ((1, 1), (4, 3), (3, 2)):
        lo, hi = log_ratio_interval(u, v)
        # Find rational endpoints on a 10^-7 grid, with a strict certificate.
        def below(n):
            return log_bounds(Fraction(n*n, 2*10**14))[1] < lo
        def above(n):
            return log_bounds(Fraction(n*n, 2*10**14))[0] > hi
        a, b = 10**7, 15*10**6
        require(below(a) and above(b), "initial bracket")
        while b-a > 1:
            m = (a+b)//2
            if below(m):
                a = m
            else:
                b = m
        while not above(b):
            b += 1
            require(b-a < 100, "wide enclosure")
        require(below(a) and above(b), "endpoint comparison")
        if u == v:
            require(a**4 < 2*10**28 < b**4, "fourth root of two")
        if 2*u == 3*v:
            require(a*a < 2*10**14 < b*b, "square root of two")
        print("PASS | g=%d/%d | %d.%07d < R_CLE(single type) < %d.%07d"
              % (u, v, a//10**7, a%10**7, b//10**7, b%10**7))


if __name__ == "__main__":
    grid_checks()
    circuit_checks()
    tree_checks()
    normalization_checks()
    check_integrand()
    value_checks()
    print("PASS | finite and series checks. Scaling and CLE arguments are analytic.")
