"""Exact finite checks for the periodic sphere-packing construction in proof.md.

Use doubled site coordinates and bit masks for subsets of coordinate labels.
All combinatorial sums, coefficient arrays, counts and bounds are exact.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations, product
from math import comb, prod
from operator import xor


class Rejected(Exception):
    pass


def check(test, reason):
    if not test:
        raise Rejected(reason)


def reject(name, reason, run):
    try:
        run()
    except Rejected as error:
        if str(error) == reason:
            print(f"REJECT {name} ({reason})")
            return
        raise
    raise Rejected(f"undetected mutation: {name}")


def mask(labels):
    return sum(1 << i for i in labels)


def members(c):
    while c:
        lowest = c & -c
        yield lowest.bit_length() - 1
        c ^= lowest


def support_counts(d):
    a = comb(d, 3) // 4
    return a, (comb(d, 5) - a * (d - 4)) // 6


def supports(d):
    return [0] + [mask(c) for size in (4, 6)
                  for c in combinations(range(d), size) if reduce(xor, c) == 0]


def separation(cs):
    distances = Counter((a ^ b).bit_count() for a, b in combinations(cs, 2))
    check(min(distances) >= 4, "overlap")
    check(all(h % 2 == 0 for h in distances), "distance mesh")
    check(4 in distances and 6 in distances, "missing shells")


def radius(c, i):
    # Twice the slab radius.
    return 6 - (c & ~(1 << i)).bit_count()


def descent(d, cs, width=radius):
    # For every normal, try every choice of two tangential labels.
    allowed = set(cs)
    count = 0
    for c in cs[1:]:
        for i in range(d):
            side = c & ~(1 << i)
            for a, b in combinations(members(side), 2):
                step = mask((i, a, b, i ^ a ^ b))
                h = c ^ step
                check(step.bit_count() == 4 and h in allowed, "support closure")
                check((h & ~(1 << i)).bit_count() < side.bit_count(), "induction order")
                if h:
                    check(width(c, i) + 1 <= width(h, i), "missing adjacent plane")
                count += 1
    return count


def slabs(d, cs, length):
    for c in cs[1:]:
        counts = []
        for i in range(d):
            half = (c >> i) & 1
            omitted = [x for x in range(half, 2 * length, 2)
                       if min(x, 2 * length - x) > radius(c, i)]
            counts.append(len(omitted))
            if c.bit_count() == 6:
                check(omitted == list(range(2 + half, 2 * length - half, 2)),
                      "interior endpoints")
                check(omitted[0] - 2 == half and omitted[-1] + 2 == 2 * length - half,
                      "axial anchors")
        s = c.bit_count()
        check(prod(counts) == (length - 8 + s)**s * (length - 7 + s)**(d-s),
              "slab count")


def coefficients(signs):
    # Equation (4). Formal variables are individual corner-line values,
    # center components and entries of the symmetric shear.
    total = Counter()
    for s in signs:
        for a in range(4):
            total["grid", a, s[:a] + s[a+1:]] += s[a]
            total["center", a] -= s[a]
            for b in range(a):
                total["strain", a, b] += s[a] * s[b]
    check(not any(total.values()), "corner balance")

    for i, j in combinations(range(4), 2):
        shear = Counter()
        for s in signs:
            w = s[i] * s[j]
            for a in range(4):
                shear["center", a] -= w * s[a]
                for b in range(a):
                    shear["strain", b, a] += w * s[a] * s[b]
        check({k: v for k, v in shear.items() if v} == {("strain", i, j): 16},
              "shear extraction")

    # Projected equation for each nonempty intersection J with the three
    # tangential axes. Grid components in J are killed by projection.
    for subset in range(1, 8):
        J = tuple(j for j in range(1, 4) if subset & (1 << (j-1)))
        row = Counter()
        for s in signs:
            offset = tuple((1 + s[j]) // 2 for j in J)
            w = s[0] * prod(s[j] for j in J)
            for a in range(4):
                row["center", a] -= w * s[a]
                if a not in J:
                    row["grid", a, offset] += w * s[a]
        expected = {("grid", 0, off): 2**(4-len(J)) * (-1)**(len(J)-sum(off))
                    for off in product((0, 1), repeat=len(J))}
        check({k: v for k, v in row.items() if v} == expected, "shift polynomial")

    # Normal pinning, averaging with each sign of the normal fixed.
    for normal in (-1, 1):
        row = Counter()
        for s in signs:
            if s[0] == normal:
                for a in range(4):
                    row["site", a] -= s[a]
                    if a:
                        row["neighbor", a, s[:a]+s[a+1:]] += s[a]
        check({k: v for k, v in row.items() if v} == {("site", 0): -8*normal},
              "normal component")


def shift_rank(m):
    # (S-I) with one row replaced by the mean constraint.
    mat = [[Fraction(int(j == (i+1) % m) - int(i == j)) for j in range(m)]
           for i in range(m-1)] + [[Fraction(1)] * m]
    for i in range(m):
        check(mat[i][i] != 0, "singular difference")
        for j in range(i+1, m):
            ratio = mat[j][i] / mat[i][i]
            mat[j] = [x-ratio*y for x, y in zip(mat[j], mat[i])]
    check(abs(prod(mat[i][i] for i in range(m))) == m, "difference determinant")


def triples(d, n):
    unused = set(range(1, d))
    blocks = []
    for _ in range(2*n):
        x = min(unused)
        y = min(a for a in unused if a ^ x in unused)
        block = (x, y, x ^ y)
        unused.difference_update(block)
        blocks.append(block)
    check(len(set(sum(blocks, ()))) == 6*n, "disjoint triples")
    return blocks


def word(n, phase, parity):
    return phase | ((parity ^ (phase.bit_count() % 2)) << (n-1))


def projections(n, make=word):
    phases = range(1 << (n-1))
    full = (1 << n) - 1
    for p in (0, 1):
        words = [make(n, h, p) for h in phases]
        for sub in range(full):
            counts = Counter(w & sub for w in words)
            check(len(counts) == 1 << sub.bit_count() and
                  set(counts.values()) == {1 << (n-1-sub.bit_count())},
                  "nonuniform lower marginal")
        for h, u in product(phases, repeat=2):
            check(words[h ^ u] ^ words[h] == word(n, u, 0), "offset parity")
        check(all(w.bit_count() % 2 == p for w in words), "wrong parity class")


def filled(blocks, w, t):
    n = len(blocks) // 2
    b = [mask(i ^ t for i in block) for block in blocks]
    return tuple(b[2*j + a] | b[2*((j+1) % n) + (a ^ ((w >> j) & 1))]
                 for j in range(n) for a in (0, 1))


def translate_checks(d, blocks, shifts):
    n = len(blocks) // 2
    for w in range(1 << n):
        tally = Counter()
        for t in shifts:
            sites = filled(blocks, w, t)
            for c in sites:
                check(c.bit_count() == 6 and reduce(xor, members(c)) == 0,
                      "invalid translate")
                tally.update(members(c))
            check(all((a ^ b).bit_count() in (6, 12) for a, b in combinations(sites, 2)),
                  "interior contact")
        check(len(tally) == d and len(set(tally.values())) == 1, "unbalanced labels")


def pairs_across_cells(blocks, d):
    # Direct, independent two-cell check for n=3, all relative cell
    # phases, before rotating or discarding any displacement information.
    by_parity = [[filled(blocks, word(3, h, p), t) for h in range(4) for t in range(d)]
                 for p in (0, 1)]
    for r in range(4*d):
        def histogram(table):
            return Counter((x, y) for q, sites in enumerate(table)
                           for x in sites for y in table[q ^ r])
        check(histogram(by_parity[0]) == histogram(by_parity[1]), "cell pair histogram")


def cycles(sites, n, close=True):
    # Construct ordered configurations directly from Hamming distances.
    # No graph adjacency list or parity test is used.
    def extend(path):
        if len(path) == n:
            yield path
            return
        for v in sites:
            if v in path:
                continue
            for j, u in enumerate(path):
                last_pair = j == 0 and len(path) == n-1
                if last_pair and not close:
                    continue
                desired = 6 if last_pair or j == len(path)-1 else 12
                if (u ^ v).bit_count() != desired:
                    break
            else:
                yield from extend(path + (v,))
    yield from extend(())


@lru_cache(None)
def axis_paths(pattern, length, trim):
    # Every changing coordinate can move by one doubled unit only.
    # On an unchanged coordinate it must stay fixed. Count by a transfer
    # matrix with cyclic boundary, allowing a grid vertex (code 2).
    def allowed(kind):
        if kind == 2:
            return range(0, 2*length+1, 2)
        if kind == 1:
            return range(3, 2*length-1-trim, 2)
        return range(2, 2*length, 2)
    count = 0
    for start in allowed(pattern[0]):
        row = {start: 1}
        for kind in pattern[1:]:
            row = {x: sum(row.get(y, 0) for y in (x-1, x, x+1))
                   for x in allowed(kind)}
        count += sum(v for x, v in row.items() if abs(x-start) <= 1)
    return count


def check_cycle_count(blocks, d, length, close=True, trim=0):
    n = len(blocks) // 2
    per_ordering = (2*(length-2))**(3*n) * (length-1)**(d-3*n)
    for w in range(1 << n):
        p = w.bit_count() % 2
        sites = filled(blocks, w, 0)
        if n == 3:
            sites += (0,)
        paths = list(cycles(sites, n, close))
        check(sum(0 not in path for path in paths) == 4*n*(1-p), "cycle multiplicity")
        if n == 3:
            check(sum(0 in path for path in paths) == 36, "grid triangles")
            rooted = Counter()
            for path in paths:
                active = reduce(int.__or__, path)
                rooted[path[0]] += 1 << active.bit_count()
            check(rooted[0] == 6144 and
                  all(rooted[c] == (2048 if p else 3072) for c in sites if c),
                  "rooted triangles")
        for path in paths:
            value = 1
            for i in range(d):
                pattern = tuple((c >> i) & 1 if c else 2 for c in path)
                # Check that two runs suffice so nonconsecutive pairs
                # attain their exact minimum, with no extra integer steps.
                bits = [b % 2 for b in pattern]
                flips = sum(a != b for a, b in zip(bits, bits[1:] + bits[:1]))
                check(flips in (0, 2), "multiple parity intervals")
                value *= axis_paths(pattern, length, trim)
            check(value == per_ordering, "coordinate multiplicity")


def bounds(d, n, inflate=False):
    # Exact large-L arithmetic. No iteration through the physical cell.
    length = d**(6*n+6) if not inflate else d**3
    volume = length**d
    four, six = support_counts(d)
    a = (length-4)**4 * (length-3)**(d-4)
    b = (length-2)**6 * (length-1)**(d-6)
    fixed = four*(volume-a) + six*(volume-b)
    size = volume + fixed + 2*n*b
    density = Fraction(size, volume)
    check(fixed <= 4*d*(four+six)*length**(d-1), "boundary bound")
    excess = Fraction(2*(2*d+16*four)*fixed, size)
    check(excess < Fraction(1, 10**20), "contact excess")
    check(abs(density - (2*n+1)) < Fraction(1, 10**20), "density")
    bad = Fraction(fixed + 2*(2*n+1)*d*(d+4)*length**(d-1), size)
    check(bad < Fraction(1, 10**20), "atypical contact neighborhood")
    err = Fraction(n*fixed*(64*six)**(n-1), size)
    check(err < Fraction(1, 10**12), "fixed-site cycles")
    count = 4*n*(2*(length-2))**(3*n)*(length-1)**(d-3*n)
    delta = Fraction(count, size)
    target = Fraction(4*n * 2**(3*n), 2*n+1)
    check(abs(delta - target) < Fraction(1, 10**20), "finite gap")
    if n == 3:
        check(target == Fraction(6144, 7), "triplet limit")
        for multiplier, num in ((3, 18432), (4, 24576)):
            check(abs(multiplier*delta - Fraction(num, 7))+err < Fraction(1, 10**12),
                  "triplet interval")
    print(f"PASS n={n}, d={d}: density within 1e-20 of {2*n+1}, "
          f"contact excess < 1e-20, gap within 1e-20 of {target}")


def main():
    print("PC-12945 | exact finite checks | integers and rational numbers")
    cs = supports(16)
    check(tuple(sum(c.bit_count() == k for c in cs) for k in (4, 6)) == support_counts(16),
          "support counts")
    separation(cs)
    for i, j in combinations(range(16), 2):
        pair = mask((i, j))
        check(any(c.bit_count() == 4 and c & pair == pair for c in cs), "unbraced pair")
    for length in (6, 7, 11):
        slabs(16, cs, length)
    steps = descent(16, cs)
    print(f"PASS d=16: {len(cs)} supports, all pairs, 3 slab lengths, {steps} descents")
    signs = list(product((-1, 1), repeat=4))
    coefficients(signs)
    for m in range(2, 18):
        shift_rank(m)
    print("PASS corner balance, 6 shears, 7 shift polynomials, normal averages, periods 2..17")

    blocks3 = triples(64, 3)
    pairs_across_cells(blocks3, 64)
    print("PASS n=3: both directed support histograms agree at all 256 cell offsets modulo parity")
    for n, d in ((3, 64), (4, 64), (5, 64), (6, 128)):
        blocks = triples(d, n)
        projections(n)
        translate_checks(d, blocks, range(d))
        for length in (6, 9):
            check_cycle_count(blocks, d, length)
        print(f"PASS n={n}: {2**n} words, every proper marginal, {d} shifts, "
              "cycle and coordinate counts at L=6,9")
        bounds(d, n)
    print("PASS rooted triangles (6144, 2048, 3072), exceptional fraction < 1e-20, "
          "fixed-site cycle contribution < 1e-12")

    print("Negative controls")
    reject("add a forbidden four-set", "overlap",
           lambda: separation(cs + [mask((0, 1, 2, 4))]))
    reject("narrow four-set slabs", "missing adjacent plane",
           lambda: descent(16, cs, lambda c, i: radius(c, i) - 2*(c.bit_count() == 4)))
    reject("omit one sign corner", "corner balance", lambda: coefficients(signs[:-1]))
    reject("omit a parity input", "nonuniform lower marginal",
           lambda: projections(4, lambda n, h, p: h | ((p ^ ((h >> 1).bit_count() % 2)) << (n-1))))
    reject("omit a label translation", "unbalanced labels",
           lambda: translate_checks(64, blocks3, range(63)))
    reject("open the triangle", "grid triangles",
           lambda: check_cycle_count(blocks3, 64, 6, close=False))
    reject("delete last half-integer", "coordinate multiplicity",
           lambda: check_cycle_count(blocks3, 64, 6, trim=2))
    reject("use too small a cell", "contact excess", lambda: bounds(64, 3, inflate=True))
    print("PASS all positive checks and 8 expected rejections")
    print("Scope: finite identities and bounds. General proof and MRJ limitations are in proof.md.")


if __name__ == "__main__":
    main()
