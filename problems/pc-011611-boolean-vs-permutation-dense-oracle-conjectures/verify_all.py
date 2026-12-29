#!/usr/bin/env python3
"""Offline finite audits for PC-11611. The general proof is in proof.md.
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Only integer and rational arithmetic is used. Bounds on series are outward.
All negative controls must fail the same tests as the positive instances.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial


class AuditFailure(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise AuditFailure(reason)


def reject(label, expected, test):
    try:
        test()
    except AuditFailure as exc:
        need(str(exc) == expected, "wrong failure in " + label + " / " + str(exc))
        print("REJECTED  " + label + "  [" + expected + "]")
        return 1
    raise AuditFailure("negative control passed / " + label)


def subsets(items):
    items = tuple(items)
    for k in range(len(items) + 1):
        yield from combinations(items, k)


def mean(values):
    a = list(values)
    return sum(a, Q(0)) / len(a)


def falling(n, k):
    return factorial(n) // factorial(n - k)


def parameters(L, precision=128):
    h, d, ell = 16 * L, 1024 * L**2, 2**14 * L
    A = 64 * L * ell**2 // d
    need(A == 2**24 * L, "entropy scale")
    D = 48 * L * A
    R, H = 16 * D, 64 * d * D
    M = 2**(L - 1)  # Upper bound for every size with this L.
    E = M * d
    F = 2**(precision * L)
    need(d >= 16 * ((h + 1) * L + 2), "graph union bound")
    need(ell >= 2**13 * 2 * L and 2**(2 * L) >= 2 * M, "walk length")
    need(4 * (2 * L + 3) * ell**2 <= d * A, "entropy comparison")
    need(12 * L <= h and 64 * 64 * 12 <= 2**16, "weight growth")
    need(2 * M * L <= 2**(3 * L), "endpoint error")
    need(2**(9 * L) >= 2**(8 * L + 1), "half-time slack")
    need(1 + 2 * 2**L <= 2**(16 + 7 * L) * L**2, "tilt slack")
    need(4 + 2 * 2**L <= 2**(6 * L), "total additive error")
    need(d <= 2**(8 * L) and 32 * L <= D <= 2**(17 * L), "clock scale")
    need(E <= 2**(9 * L) and R + 1 <= 2**(20 * L), "record size")
    # Use 3 > e and (e^2/32)^H < 2^(-H). Compare exponents
    # instead of ever allocating integers with D or H bits.
    need(3 * E <= 2**(10 * L) and 14 * D >= 19 * L + 1, "count tail")
    need(9 * E * (R + 1) * 2**(9 * L + 1) <= F, "count rounding")
    need(9 * (E * R)**2 * 2**(9 * L) <= F, "time collision")
    need(2 * M == 2**L and H >= 10 * L, "long trace")


def graph_witness(neighbors):
    """A graph with actual pruning, certified by cardinality inequalities."""
    n, L = 32768, 16
    d, h = 1024 * L**2, 16 * L
    clique = d // n
    # Complete multigraph off a special vertex. It has d incident
    # edges equally spread over 'neighbors' ordinary vertices.
    need(d % neighbors == 0 and clique * n == d, "edge multiplicity")
    need(clique * (n - 2) + d // neighbors <= 2 * d, "degree")
    # A singleton special W may lose up to h neighbors.
    need((neighbors - h) * (d // neighbors) * 8 >= d, "special vertex cut")
    # Other W have at least |W|/2 ordinary vertices and >= n/4
    # ordinary targets, sufficient even without the exceptional edges.
    need(n - 1 - (2 * n) // 3 - n // 16 >= n // 4, "targets")
    need(clique * (n // 4) * 8 >= 2 * d, "ordinary cut")
    # Pin the entire neighborhood. The special vertex must be pruned.
    need(neighbors < n // 32 and h <= neighbors, "pruning allowance")
    m = n - 1 - neighbors
    need(16 * clique * (m - m // 2) >= d, "pruned expansion")


def weight_cap(cap=32):
    # Units of 1/32. Once saturated, all other positions can be set
    # aside without paying an extra term, even if no edge was deleted.
    for n in range(1, 161):
        for s in range(n + 1):
            w = min(32 * s, cap * n // 32)
            need(32 * w >= 32 * s, "initial weight")
            if 32 * s >= n:
                need(w == min(32 * n, cap * n // 32), "saturated weight")


# A permutation tuple on three positions and two positions. Work with
# concatenated tables and shifted labels so every swap is unambiguous.
ID = tuple(range(5))
SPACE = tuple(x + y for x in permutations(range(3))
              for y in permutations(range(3, 5)))
EDGES = ((0, 1), (1, 2), (0, 2), (3, 4))


def swap(x, e):
    a, b = e
    z = list(x)
    z[a], z[b] = z[b], z[a]
    return tuple(z)


def inverse(x):
    return tuple(x.index(i) for i in range(len(x)))


def sign(x):
    return (-1)**sum(x[i] > x[j] for i, j in combinations(range(len(x)), 2))


def density(x):
    return 1 + sign(x)


def fibers(space, pins):
    result = defaultdict(list)
    for x in space:
        result[tuple(x[i] for i in pins)].append(x)
    return tuple(tuple(v) for v in result.values())


FIBERS = tuple((s, v) for s in subsets(ID) for v in fibers(SPACE, s))


def joint_source(f):
    need(sum(map(f, SPACE)) == len(SPACE), "normalization")
    for s, fiber in FIBERS:
        i = sum(t < 3 for t in s)
        den = falling(3, i) * falling(2, len(s) - i)
        need(den * len(fiber) == len(SPACE), "tuple comparator")
        # delta = 1/3, i.e. the cube of the likelihood ratio is <= den.
        for fn in (lambda x: x, inverse):
            ratio = mean(f(fn(x)) for x in fiber)
            need(ratio**3 <= den, "joint cylinder")


def log_unit(x, terms=20):
    """Enclose log(x) on [1,2] by the atanh series and a geometric tail."""
    need(1 <= x <= 2, "log range")
    t = (x - 1) / (x + 1)
    need(isinstance(t, Q), "rational argument")
    lower = sum(2 * t**j / j for j in range(1, 2 * terms, 2))
    return lower, lower + 2 * t**(2 * terms + 1) / ((2 * terms + 1) * (1 - t*t))


LOG2 = log_unit(Q(2))


@lru_cache(None)
def log_bounds(q):
    q = Q(q)
    need(q > 0, "positive argument")
    k = q.numerator.bit_length() - q.denominator.bit_length()
    if q < Q(2)**k:
        k -= 1
    a, b = log_unit(q / Q(2)**k)
    return a + k * LOG2[k < 0], b + k * LOG2[k >= 0]


def entropy_interval(values):
    z = mean(values)
    terms = [(x, log_bounds(x)) for x in values]
    l, u = log_bounds(z)
    return (mean(x * a for x, (a, _) in terms) - z * u,
            mean(x * b for x, (_, b) in terms) - z * l)


def maximum_test(g, p, base):
    """Check active-fiber inequalities (8)-(13) using exp(p eta/32)=base."""
    def units(s):
        return 3 * int(any(i < 3 for i in s)) + 2 * int(any(i >= 3 for i in s))

    def score(s, fiber):
        return mean(g[x]**p for x in fiber) / base**units(s)

    best = max(score(s, f) for s, f in FIBERS)
    active = 0
    for s, fiber in FIBERS:
        if score(s, fiber) != best:
            continue
        active += 1
        z = mean(g[x]**p for x in fiber)
        for e in EDGES:
            drift = mean(g[x]**(p-1) * (g[swap(x, e)] - g[x]) for x in fiber)
            need(drift <= 0, "active swap sign")
            if set(e).isdisjoint(s):
                energy = mean((g[x]**(p//2) - g[swap(x, e)]**(p//2))**2
                              for x in fiber)
                need(-drift * p**2 >= 2 * (p-1) * energy, "edge dissipation")
        lo, hi = entropy_interval([g[x]**p for x in fiber])
        need(hi - lo < Q(1, 10**9), "entropy precision")
        for deleted in subsets(EDGES):
            # On these small components every positive pin count saturates.
            # Further set aside components touched by a deleted edge.
            omit = set(s).union(*(set(e) for e in deleted))
            B = tuple(i for i in ID if any((j < 3) == (i < 3) for j in omit))
            j = units(B) - units(s)
            need(j <= 32 * 64 * len(deleted), "pin charge")
            for part in fibers(fiber, B):
                need(mean(g[x]**p for x in part) <= z * base**j, "fiber mean")
            energy = sum(mean((g[x]**(p//2) - g[swap(x, e)]**(p//2))**2
                              for x in fiber) for e in EDGES if set(e).isdisjoint(B))
            # Constant 8 suffices in (6) on these complete graphs.
            if len({g[x] for x in fiber}) > 1:
                need(hi <= z * j * log_bounds(base)[0] + 8 * energy,
                     "entropy split")
    return active, best


def active_norms():
    total = 0
    for p in (2, 4):
        for base in (Q(5, 4), Q(4)):
            g = {x: (1 + 8 * (x[3] == 3)) * (10 + x[0] + int(sign(x) == 1))
                 for x in SPACE}
            count, best = maximum_test(g, p, base)
            need(count > 0, "maximum attained")
            total += count
            for e in EDGES:
                moved = {x: g[swap(x, e)] for x in SPACE}
                need(maximum_test(moved, p, base)[1] == best, "jump invariance")
    return total


def exp_series(y, last):
    """Bound exp(y) from below and above for integer 0 <= y < last+2."""
    need(0 <= y < last + 2, "series tail ratio")
    partial = sum(Q(y**j, factorial(j)) for j in range(last + 1))
    rem = Q(y**(last + 1), factorial(last + 1)) / (1 - Q(y, last + 2))
    return partial, partial + rem


def half_kernel(edges):
    """Time 2. Enumerate the Poisson series by integer path counts.
    Return a rational probability vector and a bound on its TV error.
    """
    n = 72
    raw = {x: Q(0) for x in SPACE}
    path = Counter({ID: 1})
    for j in range(n + 1):
        need(sum(path.values()) == len(edges)**j, "word count")
        nxt = Counter()
        for x, count in path.items():
            raw[x] += Q(2**j * count, factorial(j))
            for e in edges:
                nxt[swap(x, e)] += count
        path = nxt
    z, top = exp_series(2 * len(edges), n)
    need(z == sum(raw.values()), "Poisson normalization")
    tv = (top - z) / z
    need(tv <= Q(1, 10**39), "kernel precision")
    return {x: v / z for x, v in raw.items()}, tv


def convolution(a, b):
    out = defaultdict(Q)
    for x, px in a.items():
        for y, py in b.items():
            out[tuple(x[i] for i in y)] += px * py
    return dict(out)


def clock_test(skip_jumps=False):
    # Condition on specified clocks each ringing once at time 2.
    # Remaining clocks run for 2 units before and after these rings.
    for frozen in subsets(EDGES):
        free = tuple(e for e in EDGES if e not in frozen)
        kernel, tv = half_kernel(free)
        first = kernel.copy()
        if not skip_jumps:
            for e in frozen:
                first = {swap(x, e): v for x, v in first.items()}
        endpoint = convolution(first, kernel)
        need(sum(endpoint.values()) == 1, "clock convolution")
        # Independently, parity changes at every ring, so the exact
        # mean of the tilt is 1 + (-1)^k exp(-8 times the free rate).
        z = sum(density(x) * endpoint[x] for x in SPACE)
        a, b = exp_series(8 * len(free), 184)
        bias = (z - 1) * (-1)**len(frozen)
        need(bias - 4 * tv <= 1 / a and bias + 4 * tv >= 1 / b,
             "prescribed parity")
        if not frozen:
            # Smaller time and coarser r than in the asymptotic theorem.
            r = Q(1, 32)
            need(max(kernel.values()) * 12 + 12 * tv <= 1 + r, "half upper")
            for x in SPACE:
                need(1 - r*r <= 12 * (endpoint[x] - 2 * tv), "convolution lower")
                need(12 * (endpoint[x] + 2 * tv) <= 1 + r, "convolution upper")
            need(1 - r <= z - 4 * tv <= z + 4 * tv <= 1 + r, "tilt normalization")


def count_cells():
    # Model count decoder at D=1. Enclose each threshold by rational
    # bounds, check all 256 cells, and certify the nonflagged decisions.
    F, R = 256, 6
    el, eu = exp_series(1, 18)
    thresholds = []
    for i in range(R + 1):
        partial = sum(Q(1, factorial(j)) for j in range(i + 1))
        lo, hi = partial / eu, partial / el
        need(0 < hi - lo < Q(1, F), "threshold width")
        thresholds.append((lo, hi))
    hits = Counter()
    decoded = 0
    for t in range(F):
        l, u = Q(t, F), Q(t + 1, F)
        ambiguous = [j for j, (a, b) in enumerate(thresholds) if a <= u and b >= l]
        hits.update(ambiguous)
        if not ambiguous:
            cnt = sum(b < l for a, b in thresholds)
            if cnt <= R:
                need(u < thresholds[cnt][0] and (cnt == 0 or l > thresholds[cnt-1][1]),
                     "cell isolation")
                decoded += 1
    need(len(hits) == R + 1 and max(hits.values()) <= 3, "count ambiguity")
    need(decoded >= 230, "decoder coverage")
    return decoded


def direct_schedule(bits):
    # Two places in the global time order for each edge.
    return tuple((t, EDGES[t % 4]) for t, on in enumerate(bits) if on)


def trace(schedule, start, backwards):
    # Look only at incident rings. Distinct integer times avoid ties.
    x = start
    prev = 8 if backwards else -1
    while True:
        candidates = [(t, e) for t, e in schedule if x in e
                      and (t < prev if backwards else t > prev)]
        if not candidates:
            return x
        prev, (a, b) = (max if backwards else min)(candidates)
        x = b if a == x else a


def discrete_lift(wrong_direction=False, local_bias=False):
    """Finite model with eight fair input bits and exact correlated tilt."""
    hist = Counter()
    lifted = Counter()
    for bits in product(range(2), repeat=8):
        schedule = direct_schedule(bits)
        x = ID
        for _, e in schedule:
            x = swap(x, e)
        for i in ID:
            need(trace(schedule, i, True) == x[i], "forward trace")
            need(trace(schedule, i, wrong_direction) == inverse(x)[i], "inverse trace")
        weight = 2 * bits[0] if local_bias else density(x)
        lifted[x] += weight
        for mask in subsets(range(8)):
            hist[mask, tuple(bits[i] for i in mask)] += weight
    need(sum(lifted.values()) == 256, "lift normalization")
    need(len(hist) == 3**8, "all patterns")
    for (mask, _), mass in hist.items():
        k = len({i % 4 for i in mask})
        # Test both the stream and bit ratios with density parameter 1/4.
        ratio = Q(mass, 2**(8 - len(mask)))
        need(ratio**4 <= 2**k <= 2**len(mask), "stream cylinder")
    # Check the exact tilt formula against the original schedule counts.
    base = Counter()
    for bits in product(range(2), repeat=8):
        x = tuple(trace(direct_schedule(bits), i, True) for i in ID)
        base[x] += 1
    need(all(lifted[x] == density(x) * base[x] for x in SPACE), "finite tilt")
    return len(hist)


def orientations(x):
    return tuple(int(x[i] > x[i+1]) for i in range(0, len(x), 2))


def pair_test(fix_all=False):
    # Three bits uniform on even parity, delta=1/3. For every complete
    # realization of the unordered image list check orientation uniformity.
    n = 6
    lists = defaultdict(Counter)
    maps = [Counter(), Counter()]
    output = Counter()
    for x in permutations(range(n)):
        bits = orientations(x)
        pairs = tuple(tuple(sorted(x[i:i+2])) for i in range(0, n, 2))
        lists[pairs][bits] += 1
        weight = 8 * int(sum(bits) == 0) if fix_all else 2 * int(sum(bits) % 2 == 0)
        output[bits] += weight
        for table, hist in zip((x, inverse(x)), maps):
            for s in subsets(range(n)):
                hist[s, tuple(table[i] for i in s)] += weight
    need(len(lists) == 90 and all(len(c) == 8 and set(c.values()) == {1}
                                 for c in lists.values()), "orientation reference")
    need(sum(output.values()) == factorial(n), "orientation normalization")
    total = 0
    for inv, hist in enumerate(maps):
        for (s, values), mass in hist.items():
            touched = len({x // 2 for x in (values if inv else s)})
            ratio = Q(mass * falling(n, len(s)), factorial(n))
            need(ratio**3 <= 2**touched, "orientation cylinder")
            total += 1
    need(all(mass == 180 * int(sum(bits) % 2 == 0) for bits, mass in output.items()),
         "decoded source")
    for k in range(1, n + 1):
        need(falling(n, k)**n >= factorial(n)**k, "factorial average")
    return total


def main():
    print("PC-11611 | exact finite audits | no sampling")
    need(7**16 <= 2**13 * 4**16, "graph exponential moment")
    for L in range(2, 257):
        parameters(L)
    graph_witness(512)
    weight_cap()
    print("PASS  255 parameter scales, graph with 512 pins, capped weights")
    joint_source(density)
    print("PASS  %d joint fibers in both directions, %d active norm cases" %
          (len(FIBERS), active_norms()))
    clock_test()
    print("PASS  16 clock subsets with rational Poisson tails, %d decoded cells" %
          count_cells())
    print("PASS  256 schedules in both directions, %d Boolean patterns" % discrete_lift())
    print("PASS  720 permutations, %d forward and inverse partial assignments" % pair_test())
    controls = [
        ("undersized clock prefix", "count rounding", lambda: parameters(16, 4)),
        ("exceptional vertex with too few neighbors", "special vertex cut",
         lambda: graph_witness(256)),
        ("late saturation", "saturated weight", lambda: weight_cap(64)),
        ("biased two-position marginal", "joint cylinder",
         lambda: joint_source(lambda x: 2 * int(x[3] == 3))),
        ("omit prescribed swaps", "prescribed parity", lambda: clock_test(True)),
        ("reverse both traces", "inverse trace", lambda: discrete_lift(True)),
        ("tilt by a single bit", "stream cylinder", lambda: discrete_lift(local_bias=True)),
        ("force all orientations", "orientation cylinder", lambda: pair_test(True)),
    ]
    failed_as_required = sum(reject(*args) for args in controls)
    need(failed_as_required == len(controls) >= 5, "negative controls")
    print("PASS  %d/%d negative controls rejected for the specified reasons" %
          (failed_as_required, len(controls)))
    print("All finite audits passed. The general implication uses the proof in proof.md.")


if __name__ == "__main__":
    main()
