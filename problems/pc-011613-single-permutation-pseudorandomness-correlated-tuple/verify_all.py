#!/usr/bin/env python3
"""Offline arithmetic checks for PC-11613. Run with python3 -I -B verify_all.py.

The general argument is in proof.md. Finite models below test particular
steps of that argument. They do not assume or test quantum pseudorandomness.
Only integers and exact rational numbers are used, including interval ends.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial


class FailedCheck(Exception):
    pass


def check(condition, label):
    if not condition:
        raise FailedCheck(label)


def reject(name, label, operation):
    """Require the same validator to fail at the intended check."""
    try:
        operation()
    except FailedCheck as error:
        if str(error) != label:
            raise
        print("REJECT", name, "-", label)
        return
    raise FailedCheck("undetected mutation " + name)


def mean(values):
    values = tuple(values)
    return F(sum(values), len(values))


def powerset(size):
    for r in range(size + 1):
        yield from combinations(range(size), r)


def compose(left, right):
    return tuple(left[i] for i in right)


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def swap(p, x, y):
    """A tuple stores the card at each position."""
    q = list(p)
    q[x], q[y] = q[y], q[x]
    return tuple(q)


def log_mantissa(x):
    """Enclose ln(x) for rational x in [1, 2] by 2 atanh((x-1)/(x+1))."""
    check(1 <= x <= 2, "mantissa range")
    z = F(x - 1, x + 1)
    square = z * z
    term, total = z, F(0)
    terms = 24
    for j in range(terms):
        total += term / (2 * j + 1)
        term *= square
    return 2 * total, 2 * (total + term / ((2 * terms + 1) * (1 - square)))


LN2 = log_mantissa(F(2))


@lru_cache(maxsize=8192)
def log_bounds(x):
    x = F(x)
    check(x > 0, "log domain")
    shift = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2) ** shift:
        shift -= 1
    lo, hi = log_mantissa(x / (F(2) ** shift))
    lo += shift * LN2[int(shift < 0)]
    hi += shift * LN2[int(shift >= 0)]
    # Outward rounding prevents artificial denominator growth on summation.
    scale = 1 << 64
    return F((lo * scale) // 1, scale), F(-((-hi * scale) // 1), scale)


def entropy_bounds(values):
    values = tuple(values)
    a = mean(values)
    if not a:
        return F(0), F(0)
    pairs = [log_bounds(F(x, a)) if x else (0, 0) for x in values]
    return tuple(mean(x * b[i] for x, b in zip(values, pairs)) for i in (0, 1))


def constants(ell_factor=32, width_factor=64, j_factor=16):
    """Monotone majorants in the proof, valid for n>=2, L>=2 and B_0>=4."""
    check(F(69, 100) < LN2[0] < LN2[1] < F(70, 100), "log enclosure")
    # b epsilon^2 / 2 = 4L, and 2n <= 2^L.  Use e>=2.
    check(F(8, 2) > 1, "spectral union bound")
    # 4J+1 <= 5J, J>=1.  Divide the pruning inequality by k_i.
    check(5 * 4 < 64 and 16 * 5 < 100**2, "pruning budget")
    check(1 - (F(1, 2) - F(1, 100)) / 2 <= F(7, 8), "walk gap")
    check(F(7, 8) ** ell_factor <= F(1, 2), "walk length")
    # 2 ln u + 4 <= 4 L.
    check(16 * ell_factor**2 * 4 <= 10**6, "entropy constant")
    # After dividing the two errors in (9) by eta, bound L by n.
    # Both residual powers of n decrease for n >= 2.
    check(j_factor >= 12, "moment exponent")
    check(F(j_factor * 2**13, 4**64) + F(2**12, 4**j_factor) <= 1,
          "moment remainder")
    # eta <= a. Use exp(eta) <= 1/(1-eta), -ln(1-x) <= x/(1-x).
    a = F(1, 2**10)
    check(1 / (1 - a) <= 2 and (1 + 2*a) / (1 - 4*a*a) <= 2,
          "half transfer")
    check(4*a / (1 - 4*a*a) <= 1, "normalization cost")
    # 16(B+1) <= 4^B by the initial value and successive ratios.
    check(16 * 5 <= 4**4 and F(6, 5) < 4, "record size")
    # Bound (14) after multiplying by n^10 <= 2^(10B).
    exponents = (-5, 13 - width_factor, 16 - width_factor)
    check(max(exponents) < 0, "time precision")
    check(sum(F(2) ** (4 * e) for e in exponents) <= 1, "decoder tail")
    # Check literal formulas as well, including near jumps of ceil(log2).
    sizes = sorted({2**i + j for i in range(1, 66) for j in (-1, 0, 1)} - {1})
    for n in sizes:
        L = (2*n - 1).bit_length()
        J = j_factor * L
        d = 16 * L * (100*J)**2
        H = 32 * L * (10**6 * L**3) * J
        B = (1 + n*d*(H + 1)).bit_length()
        K = 16 * (H + B)
        w = width_factor * B
        check(n*d + n <= 2**B and n*d*K <= 2**(3*B), "decoder sizes")
        check(F(J*n*n, 2**(64*L)) + F(n*n, 2**J) <= F(1, n**10),
              "literal moment remainder")
        check(F(1, 2**(15*B)) + F(2**(3*B) + 2**(6*B), 2**w)
              <= F(1, n**10), "literal decoder tail")
    return len(sizes)


def route_check(broken=False):
    """A doubled complete graph with loops on 6 positions, two deleted.

    Check the bridge weighting, edge loads and endpoint interchange by
    enumerating the walks. Parallel copies have identical loads by symmetry.
    """
    u, d, ell = 4, 12, 4
    vertices = tuple(range(u))
    Q = [[F(2, 2*d) if i != j else 1 - F(2*(u-1), 2*d)
          for j in vertices] for i in vertices]
    bridges = defaultdict(list)
    for walk in product(vertices, repeat=ell + 1):
        prob = F(1)
        path = []
        for x in walk:
            if x in path:
                path = path[:path.index(x) + 1]
            else:
                path.append(x)
        for x, y in zip(walk, walk[1:]):
            prob *= Q[x][y]
        hops = list(zip(path, path[1:]))
        cards = vertices
        for x, y in hops + ([] if broken else hops[:-1][::-1]):
            cards = swap(cards, x, y)
        check(cards == swap(vertices, walk[0], walk[-1]), "endpoint swap")
        bridges[walk[0], walk[-1]].append((walk, prob))
    loads = Counter()
    for records in bridges.values():
        transition = sum(p for _, p in records)
        check(transition >= F(1, 2*u), "walk minorization")
        for walk, prob in records:
            mass = prob / (u * transition)
            check(mass <= 2*prob, "bridge density")
            for x, y in zip(walk, walk[1:]):
                if x != y:
                    loads[tuple(sorted((x, y)))] += mass / 2
    check(len(bridges) == u*u and max(loads.values()) <= F(2*ell, d),
          "per-copy congestion")
    return u ** (ell + 1)


def sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i+1:])


def fibers(states, budgets):
    """All nonempty fibers specifying exactly these numbers of positions."""
    choices = [tuple(combinations(range(len(p)), r))
               for p, r in zip(states[0], budgets)]
    for slots in product(*choices):
        groups = defaultdict(list)
        for index, state in enumerate(states):
            key = tuple(p[x] for p, group in zip(state, slots) for x in group)
            groups[key].append(index)
        for group in groups.values():
            yield slots, tuple(group)


def parity_check(denominator=3):
    """Check the opening example on S_2 x S_3 at delta=1/denominator."""
    space = tuple(product(permutations(range(2)), permutations(range(3))))
    support = {s for s in space if sign(s[0]) == sign(s[1])}
    check(len(support) == 6 and len({b for a, b in support}) == 6,
          "determination given the second factor")
    count = 0
    for states in (space, tuple((inverse(a), inverse(b)) for a, b in space)):
        for r, t in product(range(3), range(4)):
            uniform_den = 12 // (factorial(2-r)*factorial(3-t))
            for _, group in fibers(states, (r, t)):
                prob = F(sum(space[i] in support for i in group), len(support))
                check(prob**denominator * uniform_den**(denominator-1) <= 1,
                      "joint density")
                if r == 0 or t <= 1:
                    check(prob * uniform_den == 1, "free swap cancellation")
                count += 1
    return count


def moment_check(choose_max=True, dissipation_scale=1):
    """Direct interval check of (6)-(8) on a genuinely coupled function.

    At level j allow 0 and 1 specified positions, respectively. At j+1
    allow 2 and 1. Maxima use the full budgets by averaging. These small
    budgets exercise the local lemma directly, independently of the very
    conservative large-n parameters used to ensure graph pruning.
    """
    states = tuple(product(permutations(range(4)), permutations(range(3))))
    index = {s: i for i, s in enumerate(states)}
    h = [100 + 60*sign(a)*sign(b) + 2*a[0] + 3*b[0] + a[1]*b[2]
         for a, b in states]
    d = 24  # double complete shifts on each group, with multiplicities
    edges = {}
    for i, size in enumerate((4, 3)):
        for x, y in combinations(range(size), 2):
            dest = []
            for s in states:
                z = list(s)
                z[i] = swap(s[i], x, y)
                dest.append(index[tuple(z)])
            edges[i, x, y] = (d // size, dest)
    outer = list(fibers(states, (0, 1)))
    inner = list(fibers(states, (2, 1)))
    tests = 0
    for p in (2, 4, 8, 16):
        Y = [v**p for v in h]
        g = [v**(p//2) for v in h]
        moments = [mean(Y[i] for i in group) for _, group in outer]
        A = (max if choose_max else min)(moments)
        lower = max(mean(g[i] for i in group) for _, group in inner)
        check(A > lower**2 or not choose_max, "strict moment gap")
        for (slots, group), value in zip(outer, moments):
            if A != value:
                continue
            # One copy of edge (0,1) in the first component is marked.
            deriv = energy = F(0)
            for (part, x, y), (copies, dest) in edges.items():
                rate = F(copies - int((part, x, y) == (0, 0, 1)), d)
                difference = mean(Y[dest[i]] - Y[i] for i in group)
                slope = mean(p*h[i]**(p-1)*(h[dest[i]] - h[i]) for i in group)
                check(slope <= difference <= 0, "maximizing fiber")
                deriv += rate * slope
                if (part == 0 and x >= 2) or (part == 1 and not {x, y}.intersection(slots[1])):
                    energy += rate * mean((g[dest[i]]-g[i])**2 for i in group) / 2
            blocks = defaultdict(list)
            for i in group:
                blocks[states[i][0][:2]].append(i)
            check(len(blocks) == 12 and all(len(G) == 4 for G in blocks.values()),
                  "subfiber partition")
            intervals = [entropy_bounds(Y[i] for i in G) for G in blocks.values()]
            ent_lo, ent_hi = (mean(v[j] for v in intervals) for j in (0, 1))
            log_hi = log_bounds(A / (lower**2))[1]
            factor = F(4*(p-1), p) * dissipation_scale
            C = 10**6 * 4**3
            check(deriv <= -factor*energy, "Dirichlet dissipation")
            check(C*energy >= ent_hi >= ent_lo >= A*log_hi > 0, "fiber entropy")
            check(deriv / (p*A) <= -factor * log_hi / (p*C), "moment derivative")
            # A deterministic marked swap merely permutes each family of fibers.
            dest = edges[0, 0, 1][1]
            check(sorted(moments) == sorted(mean(Y[dest[i]] for i in G) for _, G in outer),
                  "prescribed swap")
            tests += 1
    return tests, len(inner)


def two_halves(normalize=True):
    """All schedules for a finite two-half example of the group calculation.

    Each half uses three optional adjacent swaps on three positions and
    one optional swap on two positions. The two halves need not mix exactly.
    """
    half = []
    for a, b, c, flip in product(range(2), repeat=4):
        p = (0, 1, 2)
        for use, x in ((a, 0), (b, 1), (c, 0)):
            if use:
                p = swap(p, x, x+1)
        half.append((inverse(p), (flip, 1-flip)))
    Usize = 12
    count = Counter(half)
    excess = max(count.values())*F(Usize, len(half)) - 1
    check(len(count) == Usize and 0 < excess <= F(1, 2), "half upper bound")
    pairs = [(i, j, (compose(y[0], x[0]), compose(y[1], x[1])))
             for i, x in enumerate(half) for j, y in enumerate(half)]
    base = Counter(z for _, _, z in pairs)
    q = {z: F(Usize * v, len(pairs)) for z, v in base.items()}
    check(len(q) == Usize and 1 - excess**2 <= min(q.values()) < 1
          < max(q.values()) <= 1 + excess, "two-half convolution")
    target = {(x, y): (1 + F(sign(x)*sign(y), 2))/Usize for x, y in count}
    out, first, second = Counter(), Counter(), Counter()
    for i, j, z in pairs:
        mass = Usize * target[z] / len(pairs)
        if normalize:
            mass /= q[z]
        first[i] += mass
        second[j] += mass
        out[z] += mass
    check(out == target, "tilted output law")
    check(max(max(first.values()), max(second.values())) <= F(2, len(half)),
          "single-half event transfer")
    return len(pairs), min(q.values()), max(q.values())


def quantiles():
    """Certify all cells of one capped Poisson quantile example.

    The alternating expansion brackets exp(-1/2) at successive odd and
    even degrees. All comparisons with the dyadic endpoints are strict.
    """
    total, term = F(1), F(1)
    for i in range(1, 21):
        term *= F(-1, 2*i)
        total += term
    low, high = total - term, total
    cap, grid = 6, 2**12
    term, cumul = F(1), F(0)
    ranges = []
    for i in range(cap):
        cumul += term
        ranges.append((low*cumul, high*cumul))
        term /= 2*(i+1)
    bad = set()
    for left, right in ranges:
        check((left*grid)//1 == (right*grid)//1, "certified threshold cell")
        bad.add((left*grid)//1)
    for j in range(grid):
        if j in bad:
            continue
        start, mid, end = F(j, grid), F(2*j+1, 2*grid), F(j+1, grid)
        below = sum(hi < start for _, hi in ranges)
        above = sum(lo > end for lo, _ in ranges)
        check(below + above == cap and below == sum(hi < mid for _, hi in ranges),
              "count cell consistency")
    check(len(bad) <= cap, "count exception budget")
    return grid, len(bad)


def event_check(wrong_direction=False):
    """Compare incident-record evaluation to a global chronological sort."""
    edges = ((0, 1), (1, 2), (2, 0))
    records = [times for length in range(3)
               for times in combinations_with_replacement(range(3), length)]
    count = 0
    for streams in product(records, repeat=len(edges)):
        events = [(t, e, j) for e, times in enumerate(streams) for j, t in enumerate(times)]
        cards = (0, 1, 2)
        for _, e, _ in sorted(events):
            cards = swap(cards, *edges[e])

        def trace(position, reverse):
            previous = None
            for _ in range(len(events) + 1):
                available = [key for key in events if position in edges[key[1]]
                             and (previous is None or (key < previous if reverse else key > previous))]
                if not available:
                    return position
                previous = (max if reverse else min)(available)
                x, y = edges[previous[1]]
                position = x + y - position
            raise FailedCheck("path overflow")

        fwd = tuple(trace(i, False) for i in range(3))
        back = tuple(trace(i, not wrong_direction) for i in range(3))
        check(fwd == inverse(cards) and back == cards, "bidirectional decoding")
        count += 1
    return count


def comparison_check(overlap=False, skip_single=False):
    """Exhaust S_6 and all partial specifications in both orientations.

    The third bit is on a second edge. Even when only one of the first
    two bits is touched, condition on both bits of that edge. Include a
    latent fair bit in a small joint reweighting with a nonuniform base.
    """
    size = 6
    pairs = ((0, 1), (1, 2) if overlap else (2, 3), (4, 5))
    edge = (0, 0, 1)
    rows = []
    joint = Counter()
    for permutation in permutations(range(size)):
        bits = tuple(int(permutation[x] < permutation[y]) for x, y in pairs)
        a, b, c = bits
        outcomes = tuple((a & (b | hidden), c) for hidden in (0, 1))
        joint.update(outcomes)
        rows.append((permutation, inverse(permutation), bits, outcomes))
    target = {(a, b): F(3 if a == b else 1, 8) for a, b in product(range(2), repeat=2)}
    check(set(joint) == set(target), "output support")
    weights = {z: target[z] * (2*factorial(size)) / joint[z] for z in target}
    masses = [mean(weights[z] for z in row[3]) for row in rows]
    check(mean(masses) == 1, "latent marginal")
    totals = []
    for direction in (0, 1):
        checked = grouped = 0
        for inputs in powerset(size):
            events = defaultdict(list)
            for i, row in enumerate(rows):
                events[tuple(row[direction][x] for x in inputs)].append(i)
            r = len(inputs)
            for images, ids in events.items():
                positions = set(images if direction else inputs)
                check(len(ids) == factorial(size-r), "partial bijection count")
                marked = {edge[t] for t, pair in enumerate(pairs)
                          if (set(pair) <= positions if skip_single else set(pair) & positions)}
                check(len(marked) <= r, "marked-edge count")
                known = [t for t, e in enumerate(edge) if e in marked]
                free = [t for t, e in enumerate(edge) if e not in marked]
                hist = defaultdict(Counter)
                for i in ids:
                    bits = rows[i][2]
                    hist[tuple(bits[t] for t in known)][tuple(bits[t] for t in free)] += 1
                for counts in hist.values():
                    check(len(counts) == 2**len(free) and len(set(counts.values())) == 1,
                          "unmarked comparison law")
                    grouped += 1
                # Independently average the likelihood over all free bit
                # settings using the unrestricted table. The event average
                # must be a convex combination of those conditional means.
                possible = []
                for fixed in hist:
                    local = []
                    for vals in product(range(2), repeat=len(free)):
                        bits = dict(zip(known, fixed))
                        bits.update(zip(free, vals))
                        a, b, c = (bits[t] for t in range(3))
                        local.extend(weights[a & (b | u), c] for u in (0, 1))
                    possible.append(mean(local))
                event_likelihood = mean(masses[i] for i in ids)
                check(min(possible) <= event_likelihood <= max(possible), "conditional lift")
                checked += 1
        totals.append((checked, grouped))
    check(totals[0] == totals[1], "orientation symmetry")
    return totals[0]


def main():
    print("PC-11613 | exact rational and interval checks")
    print("PASS constants and inequalities | size probes", constants())
    print("PASS parity example | forward and inverse specifications", parity_check())
    print("PASS walk bridges and transpositions | walks", route_check())
    tested, inner = moment_check()
    print("PASS moment derivatives | powers", tested, "| inner fibers", inner)
    schedules, low, high = two_halves()
    print("PASS convolution and joint tilt | schedules", schedules, "| density range", low, high)
    cells, ambiguous = quantiles()
    print("PASS Poisson quantiles | cells", cells, "| flagged", ambiguous)
    print("PASS local forward and inverse evaluation | schedules", event_check())
    events, groups = comparison_check()
    print("PASS comparison lift | partial bijections per direction", events,
          "| conditioned groups per direction", groups)
    reject("short routing walk", "walk length", lambda: constants(ell_factor=1))
    reject("low final moment", "moment exponent", lambda: constants(j_factor=4))
    reject("coarse time cells", "time precision", lambda: constants(width_factor=12))
    reject("overstate parity density", "joint density", lambda: parity_check(denominator=4))
    reject("omit path return", "endpoint swap", lambda: route_check(broken=True))
    reject("minimize over fibers", "maximizing fiber", lambda: moment_check(choose_max=False))
    reject("inflate decay rate", "Dirichlet dissipation", lambda: moment_check(dissipation_scale=32))
    reject("omit likelihood denominator", "tilted output law", lambda: two_halves(normalize=False))
    reject("inverse in forward order", "bidirectional decoding", lambda: event_check(wrong_direction=True))
    reject("overlap comparison pairs", "unmarked comparison law", lambda: comparison_check(overlap=True))
    reject("ignore single touches", "unmarked comparison law", lambda: comparison_check(skip_single=True))
    print("PASS all checks | 11 negative controls rejected")


if __name__ == "__main__":
    main()
