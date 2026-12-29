"""Exact finite checks for the fixed-nullity laws. Standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import factorial as fac, gcd, prod


class CheckError(Exception):
    pass


def check(condition, reason):
    if not condition:
        raise CheckError(reason)


def same(actual, expected, name):
    check(actual == expected, f"{name} got {actual!r}, expected {expected!r}")


def bit(i):
    return 1 << i


def indices(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask -= b


def rank(rows, n):
    """Rational rank of binary rows by fraction-free elimination."""
    pivots = {}
    for mask in rows:
        a = [int(bool(mask & bit(i))) for i in range(n)]
        for j in range(n):
            if a[j] == 0:
                continue
            if j not in pivots:
                pivots[j] = a
                break
            b = pivots[j]
            x, y = a[j], b[j]
            g = gcd(x, y)
            for k in range(j, n):
                a[k] = (y // g) * a[k] - (x // g) * b[k]
    return len(pivots)


def active(rows, n, r):
    # e_i is outside the row span for every active column i.
    return all(rank((*rows, bit(i)), n) > r for i in range(n))


def closed(internal, exterior, d, r):
    # Compare the nullities before and after adding all saturated columns.
    h = len(internal)
    sat = [x for x in exterior if x.bit_count() == d]
    if not sat:
        return True
    top = list(internal)
    for j, x in enumerate(sat, h):
        for i in indices(x):
            top[i] |= bit(j)
    return rank(top + list(exterior), h + len(sat)) == r + len(sat)


def adjacency(n, edges):
    a = [0] * n
    for i, j in edges:
        check(i != j and not (a[i] & bit(j)), "non-simple edge")
        a[i] |= bit(j)
        a[j] |= bit(i)
    return tuple(a)


def graph_rows(n, d, regular=False):
    """Fix the smallest unfinished label, then choose its higher neighbors."""
    a = [0] * n

    def extend(i):
        if i == n:
            yield tuple(a)
            return
        t = a[i].bit_count()
        avail = [j for j in range(i+1, n) if a[j].bit_count() < d]
        for k in range(d - t, -1, -1):
            if (regular and t + k != d) or t + k == 1:
                continue
            for nbrs in combinations(avail, k):
                for j in nbrs:
                    a[i] |= bit(j)
                    a[j] |= bit(i)
                yield from extend(i + 1)
                for j in nbrs:
                    a[i] ^= bit(j)
                    a[j] ^= bit(i)

    yield from extend(0)


@lru_cache(maxsize=8192)
def viable(masks, h):
    # Every stored row is a distinct binary mask. At cost at least
    # h(d-2)/2 a competitive completion must have rank <= h/2.
    r = rank(masks, h)
    return 2*r <= h and active(masks, h, r)


def completions(res, d, budget, masks, low=0):
    """List unordered exterior rows by increasing (least index, bit mask)."""
    if not any(res):
        yield ()
        return
    i = next(j for j, x in enumerate(res) if x)
    others = [j for j in range(i+1, len(res)) if res[j]]
    if sum(res) < 2 * max(res):
        return
    for s in range(2, min(d, 2 + budget, len(others) + 1) + 1):
        for group in combinations(others, s - 1):
            mask = bit(i) + sum(bit(j) for j in group)
            if mask < low:
                continue
            extended = masks
            if mask not in masks:
                extended = tuple(sorted(masks + (mask,)))
                if not viable(extended, len(res)):
                    continue
            new = list(res)
            for j in (i,) + group:
                new[j] -= 1
            for rest in completions(new, d, budget - (s-2), extended,
                                    mask if new[i] else 0):
                yield (mask,) + rest


def falling(d, t):
    return prod(range(d - t + 1, d + 1))


def weight(d, inner, outer, symmetry=True):
    h = len(inner)
    e = sum(x.bit_count() for x in inner) // 2
    edges = d*h - e
    num = fac(d)**h * prod(falling(d, x.bit_count()) for x in outer)
    copies = prod(fac(c) for c in Counter(outer).values()) if symmetry else 1
    return F(num, d**edges * fac(h) * copies)


def census(d):
    # Any pattern relevant through cost 3(d-2) has at most six active vertices.
    sums = defaultdict(F)
    counts = Counter()
    rejected = 0
    for h in range(2, 7):
        for inner in graph_rows(h, d):
            r0 = rank(inner, h)
            # Coloop tests are monotone under appending rows.
            if 2*r0 > h or not active(inner, h, r0):
                continue
            res = [d - x.bit_count() for x in inner]
            budget = (6 - h)*(d - 2)
            # A candidate can improve a threshold among 1,2,3 only at
            # or below the corresponding cost. Rank can only increase.
            if 2 * min(3, h - r0) < h:
                continue
            budget = min(budget, (2 * min(3, h-r0) - h)*(d - 2))
            for outer in completions(res, d, budget, tuple(sorted(set(inner)-{0}))):
                rows = inner + outer
                r = rank(rows, h)
                k = h - r
                m = d*h - sum(x.bit_count() for x in inner)//2 - h - len(outer)
                if m > min(3, k)*(d-2) or not active(rows, h, r):
                    continue
                if not closed(inner, outer, d, r):
                    rejected += 1
                    continue
                same(2*m, h*(d-2) + sum(x.bit_count()-2 for x in outer),
                     "cost identity")
                same([sum(bool(x & bit(i)) for x in rows) for i in range(h)],
                     [d]*h, "column sums")
                sums[k, m, h] += weight(d, inner, outer)
                counts[k, m, h] += 1
    return dict(sums), counts, rejected


def pair_sum(d, b, drop_cross=False):
    """A separate labelled graph sum over the b twin classes."""
    links = list(combinations(range(b), 2))
    ans = F(0)
    for e in range(1 if drop_cross else len(links)+1):
        for edges in combinations(links, e):
            left = [d - 2 * sum(i in edge for edge in edges) for i in range(b)]
            if min(left, default=0) < 0:
                continue
            w = sum(left)
            ans += F(fac(d)**(2*b) * (d*(d-1))**w,
                     2**b * fac(b) * d**(4*e+2*w) * prod(fac(x) for x in left))
    return ans


def mixed(d):
    return F(fac(d)**5 * falling(d, 2)**(d-3) * falling(d, 3)**(d-2),
             12 * d**(5*d-6) * fac(d-3) * fac(d-2))


def block(d):
    return F(fac(d)**(2*d), 2 * fac(d)**2 * d**(d*d))


def prediction(d):
    u = d-2
    expected = {(b, b*u, 2*b): pair_sum(d, b) for b in (1, 2, 3)}
    if d == 3:
        expected[4, 3, 6] = block(3)
    else:
        expected[3, 3*u, 5] = mixed(d)
    return expected


def cubic(k, tail=False):
    a, b = divmod(k, 4)
    c = block(3)**a / fac(a) * pair_sum(3, b)
    if tail and b == 3:
        c += block(3)**(a+1) / fac(a+1)
    return 3*a+b, c


def small_graphs(n):
    dist = Counter()
    twin_free = 0
    for rows in graph_rows(n, 3, regular=True):
        k = n - rank(rows, n)
        dist[k] += 1
        if k and len(set(rows)) == n:
            twin_free += 1
    return dict(sorted(dist.items())), twin_free


def inv_mod(a, mod):
    """Invert over a prime-power ring. A pivot must be a unit."""
    n = len(a)
    b = [list(row) + [int(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        t = next((i for i in range(j, n) if gcd(b[i][j], mod) == 1), None)
        check(t is not None, "no unit pivot")
        b[t], b[j] = b[j], b[t]
        s = pow(b[j][j], -1, mod)
        b[j] = [x*s % mod for x in b[j]]
        for i in range(n):
            if i != j:
                c = b[i][j]
                b[i] = [(x-c*y) % mod for x, y in zip(b[i], b[j])]
    w = [row[n:] for row in b]
    for i in range(n):
        for j in range(n):
            same(sum(a[i][t]*w[t][j] for t in range(n)) % mod,
                 int(i == j), "inverse equation")
    return w


def twin_triple(mod):
    """Exhaust every interior and terminal assignment on K_{3,2}."""
    # Interior coordinates 0,1,2 have the same column. Two independent
    # differences vanish at the terminals. Fix coordinates 0 and 1.
    m = adjacency(5, [(i,j) for i in range(3) for j in (3,4)])
    nbrs = [tuple(indices(row)) for row in m]
    before, after = Counter(), Counter()
    for z in product(range(mod), repeat=5):
        a = tuple(sum(z[j] for j in row) % mod for row in nbrs)
        key = z[3:] + a[3:]
        if a[:3] == (0,0,0):
            before[key] += 1
        if ((a[0]+z[0]) % mod, (a[1]+z[1]) % mod, a[2]) == (0,0,0):
            same(z[:2], (0,0), "both interior pivots")
            after[key] += 1
    expected = Counter((x, (-x) % mod, f, f) for x in range(mod) for f in range(mod))
    same(after, expected, "modified relation")
    same(before, Counter({k: mod**2 for k in expected}), "original relation")
    return len(after)


def deletion(mod, pivot=0, correction=1):
    # Vertices 0,1 are twins. Terminals 10,11 have degree two.
    edges = [(i, j) for i in (0, 1) for j in (2, 3, 4)]
    edges += [(2,5), (3,6), (4,7), (10,5), (10,6), (11,7), (11,8),
              (9,5), (9,7), (9,8), (6,8)]
    rows = adjacency(12, edges)
    same([m.bit_count() for m in rows], [3]*10 + [2, 2], "residual degrees")
    same(rows[0], rows[1], "local mode")
    parent, core = 10, 11
    children = tuple(indices(rows[parent]))
    fine = [i for i in range(12) if i != parent]
    check(all(not (rows[i] & sum(bit(j) for j in children + (core,)))
              for i in children + (core,)), "terminal independence")

    def chart(ids, shift):
        a = [[int(bool(rows[i] & bit(j))) + int(i == j == pivot)
              + shift * int(i == j == core) for j in ids] for i in ids]
        inv = inv_mod(a, mod)
        return {i: {j: inv[s][t] for t, j in enumerate(ids)}
                for s, i in enumerate(ids)}

    coarse = chart(list(range(12)), 1)
    small = chart(fine, 0)
    # The coarse core column is a nonzero kernel vector before the
    # core shift. The fine matrix already has an inverse with no shift.
    same(coarse[core][core], 1, "coarse shift necessary")
    for j in (parent, core):
        same(coarse[pivot][j], 0, "coarse twin gauge")
    for j in children + (core,):
        same(small[pivot][j], 0, "fine twin gauge")
    # Check every pair of finer sources. Undo the core shift in the
    # coarser chart, retaining the value -t at the deleted terminal.
    for g in range(mod):
        for t in range(mod):
            y = {i: (small[i][core]*g + t*sum(small[i][j] for j in children)) % mod
                 for i in fine}
            fu = sum(y[i] for i in children) % mod
            corrected = (g + correction*y[core]) % mod
            for i in range(12):
                z = (coarse[i][core]*corrected + coarse[i][parent]*fu) % mod
                same(z, (-t) % mod if i == parent else y[i], "parent transfer")
    return tuple(coarse[i][j] for i in (core, parent) for j in (core, parent))


def controls(observed):
    bad = 0

    def reject(label, fn):
        nonlocal bad
        try:
            fn()
        except CheckError as err:
            bad += 1
            print(f"REJECT {label} [{str(err).split(' got ')[0]}]")
            return
        raise CheckError(f"negative control accepted {label}")

    reject("lost exterior factorial", lambda: same(
        weight(3, (0,0), (3,3,3), False), observed[1,1,2], "twin mass"))
    reject("omitted internal square", lambda: same(
        pair_sum(3, 2, True), observed[2,2,4], "two-mode mass"))
    reject("unsaturated interpretation of K33", lambda: check(
        closed((0,0,0), (7,7,7), 3, 1), "hidden modes on exterior"))
    reject("merged exact and tail at three", lambda: same(
        cubic(3, True), cubic(3, False), "four-mode tie"))
    reject("independent-pair exponent at four", lambda: same(
        4, cubic(4)[0], "component exponent"))
    reject("omitted local pivot", lambda: deletion(25, None))
    reject("wrong diagonal sign", lambda: deletion(25, 0, -1))
    reject("dependent rows counted as full rank", lambda: same(
        rank((3, 3, 3), 2), 2, "binary row rank"))
    reject("nonunit division", lambda: inv_mod([[5]], 25))
    same(bad, 9, "negative controls")
    print("Negative controls rejected 9/9")


def main():
    print("PC-14428 | exact finite checks")
    print("d  k  cost  active  labelled patterns  leading mass")
    for d in range(3, 7):
        sums, counts, rejected = census(d)
        same(sums, prediction(d), "exhaustive pattern census")
        if d == 3:
            observed = sums
            check(rejected > 0, "closure filter not exercised")
        for (k, m, h), mass in sorted(sums.items()):
            print(d, k, m, h, counts[k,m,h], mass)
        print("closure exclusions", rejected)
    for d in range(3, 33):
        ad = F(fac(d)*(d-1)**d, 2*d**d)
        same(pair_sum(d, 1), ad, "single pair formula")
        same(pair_sum(d, 2), ad**2 / 2 * (1 + F(d*d, (d-1)**2)),
             "two pair formula")
    print("Single and double pair formulas verified for d = 3..32")
    same(block(3), F(8,243), "K33 mass")
    same([pair_sum(3, b) for b in range(4)],
         [F(1), F(8,9), F(104,81), F(1984,2187)], "cubic residues")
    same(cubic(3, True)[1], F(2056,2187), "third tail mass")
    same(cubic(4)[1] / cubic(3, True)[1], F(9,257), "conditional tie")
    print("Cubic laws | k, exponent, exact mass, tail mass")
    for k in range(1, 9):
        m, mass = cubic(k)
        same(m, (3*k+3)//4, "cubic exponent")
        print(k, m, mass, cubic(k, True)[1])
    for mod in (3, 9):
        pairs = twin_triple(mod)
        print("Boundary invariance | modulus", mod, "| assignments", mod**5,
              "| arrays", pairs)
    for mod in (5, 25, 49):
        same(deletion(mod, 0), deletion(mod, 1), "pivot invariance")
        print("Deletion and pivot checks | modulus", mod, "| source pairs", mod**2)
    samples = {4: ({0:1}, 0), 6: ({2:60, 4:10}, 60),
               8: ({0:15995, 1:3360}, 0)}
    for n in (4, 6, 8):
        dist, count = small_graphs(n)
        same(sum(dist.values()), {4:1, 6:70, 8:19355}[n], "cubic graph count")
        same((dist, count), samples[n], "small graph nullities")
        print("Cubic n", n, "| nullity frequencies", dist, "| singular without twins", count)
    controls(observed)
    print("PASS | finite identities and exhaustive ranges only")


if __name__ == "__main__":
    main()
