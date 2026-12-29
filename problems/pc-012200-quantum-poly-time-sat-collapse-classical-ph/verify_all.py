"""PC-12200. Deterministic finite checks for proof.md, using integers and rationals.

No file access, networking, randomness, external packages or worker processes.
The checks concern finite identities. The asymptotic proof is in proof.md.
"""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


class Violation(Exception):
    """A failed check, carrying a stable identifier for mutation testing."""


def require(truth, identifier):
    if not truth:
        raise Violation(identifier)


def bit(x, i):
    return (x >> i) & 1


def pop(x):
    return bin(x).count("1")


def shape(m, d):
    c = F(1, 2)
    result = []
    for i in range(1, d + 1):
        goal = F(1, 2 if i == d else 2 ** (2 * m))
        value, power = F(1), 0
        while value > goal:
            previous = value
            value *= 1 - c
            power += 1
        require(value <= goal < previous, "minimal fan-in")
        c = value
        result.append(power)
    return result


def tree(leaves, sizes, dual=False):
    nodes = [1 - x if dual else x for x in leaves]
    for level, fan in enumerate(sizes):
        gate = any if (level % 2) ^ dual else all
        require(len(nodes) % fan == 0, "complete level")
        nodes = [int(gate(nodes[i:i+fan])) for i in range(0, len(nodes), fan)]
    require(len(nodes) == 1, "single root")
    return nodes[0]


def check_projection(mutate=False):
    # A concrete projection onto one distinct variable per top child.
    # This verifies the use of a successful projection, not its probability.
    checked = 0
    for d in (3, 4):
        sizes = shape(1, d)
        require(sizes[0] == 2, "bottom fan-in")
        count = sizes[-1]
        neutral = d % 2
        for z in range(1 << count):
            live = [bit(z, i) for i in range(count)]
            projection = [live[0] if mutate else x for x in live]
            leaves = [x for x in projection for _ in range(prod(sizes[:-1]))]
            raw = tree(leaves, sizes)
            require(raw == (all(live) if neutral else any(live)), "distinct live variables")
            output = tree(leaves, sizes, bool(neutral))
            require(output == (raw ^ neutral), "root dualization")
            if sum(x != neutral for x in live) <= 1:
                require(output == int(any(x != neutral for x in live)), "reversing star")
            checked += 1
    return checked


def check_paths():
    # Every complete depth-2 decision tree on 4 bits, including repeated queries.
    n = 0
    for a, l, r in product(range(4), repeat=3):
        for outputs in range(16):
            def evaluate(x):
                branch = bit(x, a)
                b = (l, r)[branch]
                return bit(outputs, 2 * branch + bit(x, b)), {a, b}
            for x in range(16):
                answer, path = evaluate(x)
                changes = {i for i in range(4) if evaluate(x ^ (1 << i))[0] != answer}
                require(changes <= path and len(path) <= 2, "decision path")
                n += 1
    return n


def check_orientations(mutate=False):
    # Three distinct row pairs with all orientations equally likely.
    # Equal pairs follow by identifying symbols. Check joint, not marginal, laws.
    count = 0
    for masks in product(range(8), repeat=3):
        target = Counter((x,) + tuple(x ^ p for p in masks) for x in range(8))
        action = []
        for z in range(8):
            swap = 0
            for i in range(3):
                if bit(z, i):
                    swap = (swap | masks[i]) if mutate else (swap ^ masks[i])
            action.append(swap)
        for z in range(8):
            actual = Counter(
                (x ^ action[z],) + tuple(x ^ action[z ^ (1 << i)] for i in range(3))
                for x in range(8)
            )
            require(actual == target, "joint swap law")
            count += 1
    return count


def check_aggregate(mutate=False):
    # Two binary rows. The three masks hit row 1, row 2, and both.
    # By relabeling the two symbols at each row the center can be 00.
    # Every f_i is arbitrary on the four possible tables.
    count = 0
    for functions in product(range(16), repeat=3):
        for b in (0, 1):
            disagree = [
                sum((bit(f, table) ^ b) << i for i, f in enumerate(functions))
                for table in range(4)
            ]
            u = disagree[0]
            v = sum(bit(disagree[i+1], i) << i for i in range(3))
            for chosen in range(1, 8):
                if u & chosen:
                    continue
                require(not (disagree[0] & chosen), "aggregate center")
                for i in range(3):
                    if bit(chosen & v, i):
                        witnesses = chosen & disagree[i+1]
                        success = (witnesses == chosen) if mutate else bool(witnesses)
                        require(success, "aggregate witnesses")
                count += 1
    return count


def check_thinning(mutate=False):
    # Exact sufficient conditions for the union bound in Lemma 2.
    # Use the variance bound 4/mean for a loss of half the selected changes.
    # The load tail uses the union bound over subsets of B^2 selected indices.
    count = 0
    for size in (16, 32, 64, 128):
        for r in (1, 3, 17, 257, 1024):
            p = F(1, (2 if mutate else 8) * r)
            mean = 256 * r * p
            require(r * p <= F(1, 8), "avoid old differences")
            overload = (1 << size) * (r * p) ** (size**2)
            require(overload < F(1, 8), "load union")
            require(1 - r * p - overload - 4 / mean >= F(1, 2), "simultaneous draw")
            for a in range(1, 13):
                depth = a + 3
                exponent = 2 * depth + 10
                require(exponent - 2 * (depth - 1) == 12, "sensitivity exponent")
                count += 1
    return count


# Toy recursion with two rows per layer. The second layer depends on
# the actual first-layer visible words. Integer bits encode the row words.
STARS = (7, 6, 5, 3)


def labels(a, x):
    first = bit(a, 0) & bit(a, 2)
    second = bit(a, 1) ^ bit(a, 2)
    third = bit(x, 0) ^ bit(x, 1) ^ bit(a, 1)
    fourth = (bit(a, 0) & bit(x, 1)) | bit(x, 0)
    return first + 2 * second + 4 * third + 8 * fourth


def visible(a, left, right):
    x = 0
    for j in range(4):
        source = right if bit(labels(a, x), j) else left
        x |= source & (1 << j)
    return x


def tests(a, x):
    # Include the labels, direct bits and a further test of the visible words.
    top = (bit(a, 2) & bit(x, 3)) ^ bit(x, 2)
    return labels(a, x) | (x << 4) | (top << 8)


def counts(worlds):
    values = [tests(a, x) for a, x in zip(STARS, worlds)]
    return tuple(sum(bit(v ^ values[0], j) for v in values[1:]) for j in range(9))


def check_recursion(mutate=False):
    distribution = Counter()
    image = Counter()
    full = 15
    seen = set()
    records = []
    for left, right in product(range(16), repeat=2):
        raw = tuple(visible(a, left, right) for a in STARS)
        central = raw[0]
        orient = labels(STARS[0], central)
        other = central ^ left ^ right
        # Independent Bernoulli(1/3) candidate bits with denominator 3^8.
        weight = 2 ** (8 - pop(left) - pop(right))
        distribution[left, right] += weight
        image[central, other] += weight
        require((central, other) not in seen, "reorientation injective")
        seen.add((central, other))
        prev = (central,) * len(STARS)
        for layer in (3, 12):
            masks = [(labels(a, x) ^ orient) & layer for a, x in zip(STARS, prev)]
            old = counts(prev)
            for row in range(4):
                if bit(layer, row):
                    require(sum(bit(mask, row) for mask in masks) == old[row], "load accounting")
            now = tuple(x ^ (mask & (central ^ other)) for x, mask in zip(prev, masks))
            require(now[0] == central, "central value")
            suffix = 12 if layer == 3 else 0
            for i, x in enumerate(now):
                expect = (raw[i] & (full ^ suffix)) | (central & suffix)
                require(x == expect, "intermediate table")
            # Replacing this entire layer, including the central word,
            # cannot change the masks just computed from the prefix.
            for replacement in (0, layer):
                altered = [((x & (full ^ layer)) | replacement) for x in prev]
                ref = labels(STARS[0], altered[0])
                again = [(labels(a, x) ^ ref) & layer for a, x in zip(STARS, altered)]
                require(again == masks, "prefix independence")
            if mutate and layer == 3:
                prev = (central,) * len(STARS)
            else:
                prev = now
        require(prev == raw, "coupled worlds")
        records.append((left, right, counts(raw)))
    require(distribution == image and sum(image.values()) == 3**8, "reference product law")
    return records


def hit(count, total, q):
    return 1 - F(total - count, total) ** q


def check_detector(mutate=False):
    count = 0
    for size, total, r in ((4, 128, 1), (5, 256, 2), (6, 512, 3)):
        q = total // (4 * r)
        require(8 * r * q >= total, "batch rounding")
        for v in range(total + 1):
            one = hit(v, total, q)
            flag = (1 - (1 - one) ** size) if mutate else one ** size
            if v <= r:
                require((1 << size) * flag <= F(1, 2**size), "detector false positives")
            if v > size**2 * r:
                # exp(-x) < 2^(-floor(x)) for x>0.
                require(1 - flag <= F(size, 2 ** (size**2 // 8)), "detector power")
            count += 1
    return count


def check_hybrids(records, mutate=False):
    # Average a randomized OR-of-flags test on the four-row recursion.
    # Each of the successive product measures changes just one right slot
    # from Bernoulli(1/3) to Bernoulli(2/3).
    means = [F(0) for _ in range(5)]
    totals = [0] * 5
    for left, right, changes in records:
        flag = 1 - prod(1 - hit(c, 3, 1)**2 for c in changes)
        for step in range(5):
            complemented = right ^ ((1 << step) - 1)
            weight = 2 ** (8 - pop(left) - pop(complemented))
            totals[step] += weight
            means[step] += weight * flag / (3**8)
    require(totals == [3**8] * 5, "product weights")
    increments = [b - a for a, b in zip(means, means[1:])]
    require(any(increments), "nonconstant detector")
    require(all(abs(x) <= F(1, 3) for x in increments), "one slot bound")
    endpoint = means[-1] - means[0]
    require(sum(increments) == endpoint, "telescoping")
    bound = 0 if mutate else sum(abs(x) for x in increments)
    require(abs(endpoint) <= bound, "hybrid bound")
    return len(means)


def check_lengths(mutate=False):
    def length(t):
        return t if mutate else 4*t*t + 2*t + 3

    limit = 8192
    lengths = [length(t) for t in range(1, limit + 1)]
    count = 0
    for m in (2, 3, 4, 5, 7, 16, 31, 64, 127):
        bottom = m
        for t in range(m, limit + 1):
            if t == bottom * bottom:
                bottom *= bottom
            prior = bisect_right(lengths, t)
            require(prior < bottom, "strictly earlier layer")
            require(bottom <= t < bottom**2, "layer coverage")
            require(length(t) == 1 + t + 1 + t + (4*t*t + 1), "encoding length")
            count += 1
    return count


def check_forrelation(mutate=False):
    # n=4, f(a,b)=(-1)^(a dot b). Check the sign promise, interference,
    # and reflection on every quarter-flip of f and both choices of sign.
    dim = 16
    f = [(-1)**pop((i >> 2) & (i & 3)) for i in range(dim)]
    walsh = [[(-1)**pop(i & j) for j in range(dim)] for i in range(dim)]
    def transform(v):
        return [sum(a*b for a, b in zip(row, v)) for row in walsh]
    require(transform(f) == [4*x for x in f], "Walsh eigenvector")
    count = 0
    for flip in combinations(range(dim), dim // 4):
        for label in (0, 1):
            g = [(2*label-1) * f[i] * (-1 if i in flip else 1) for i in range(dim)]
            wg = transform(g)
            corr = F(sum(x*y for x, y in zip(f, wg)), dim*4)
            require(2*corr == 2*label-1, "row sign")
            # Both branches in units of 1/(2D).
            initial = [4*x + sign*y for sign in (1, -1) for x, y in zip(f, wg)]
            norm = (2 * dim)**2
            require(sum(x*x for x in initial) == norm, "interference norm")
            p = F(sum(x*x for x in initial[:dim]), norm)
            require(p == (1 + corr) / 2, "branch weight")
            reflected = initial[:dim] + [-x for x in initial[dim:]]
            overlap = sum(x*y for x, y in zip(initial, reflected))
            # Reflection about initial. Keep a common extra denominator norm.
            final = [2*overlap*x - norm*y for x, y in zip(initial, reflected)]
            require(sum(x*x for x in final) == norm**3, "reflection norm")
            p0 = F(sum(x*x for x in final[:dim]), norm**3)
            require(p0 == p*(4*p-3)**2, "amplification identity")
            require((p0 if mutate else 1-p0) == label, "decoded label")
            count += 1
    return count


def check_coherent(mutate=False):
    # Integer-scaled 4-dimensional Walsh circuit. Compute both squared
    # distances and squared acceptance differences (a stronger L2 bound).
    h = [[(-1)**pop(i & j) for j in range(4)] for i in range(4)]
    checked = 0
    for q in (1, 2, 3):
        states = []
        for oracle in range(16):
            v = [1, 1, 1, 1]
            for _ in range(q):
                w = [x * (-1)**bit(oracle, i) for i, x in enumerate(v)]
                v = [sum(x*y for x, y in zip(row, w)) for row in h]
            states.append(v)
        norm = 4 ** (q + 1)
        require(all(sum(x*x for x in v) == norm for v in states), "unitary norm")
        for center in range(16):
            v = states[center]
            for masks in ((1, 2, 4, 8), (3, 5, 10, 12), (0, 2, 9, 11), (7, 7, 1, 0)):
                load = max(sum(bit(mask, i) for mask in masks) for i in range(4))
                delta = F(load, len(masks) * (2 if mutate else 1))
                distance, change = 0, 0
                for mask in masks:
                    w = states[center ^ mask]
                    distance += sum((a-b)**2 for a, b in zip(v, w))
                    change += (sum(a*a-b*b for a, b in zip(v[:2], w[:2])))**2
                require(F(distance, norm * len(masks)) <= 4*q*q*delta, "query distance")
                require(F(change, norm**2 * len(masks)) <= 16*q*q*delta, "query output")
                checked += 1

    # A large symmetric family. The alternative marks a single address.
    # The state is (a at the marked position, b elsewhere)/sqrt(M).
    # Diffusion uses the exact mean of the post-query amplitudes.
    total = 4096
    a = b = F(1)
    for q in range(1, 5):
        average = (-a + (total-1)*b) / total
        a, b = 2*average+a, 2*average-b
        require(a*a + (total-1)*b*b == total, "diffusion norm")
        square = ((a-1)**2 + (total-1)*(b-1)**2) / total
        require(square <= F(4*q*q, total), "singleton bound")
        require(F(16*q*q, total) < F(1, 9), "gap contradiction")
        checked += 1
    return checked


def check_scaling():
    # Example finite envelopes, not claims about the constants of external results.
    # t >= 64 implies 2^t 2^(-t^2/4) <= 2^(-t). The
    # discrete ratio bound gives a geometric tail.
    count = 0
    for t in range(64, 1025):
        require(t - (t*t // 4) <= -t, "row exponent")
        require(((t+1)**2 // 4) - (t*t // 4) >= 2, "tail ratio")
        count += 1
    # Check the final query inequality in (5)-(6) without huge powers of M.
    for m in (2**18, 2**19, 2**20):
        for d, levels, clock in ((3, 3, 4), (5, 4, 8), (10, 5, 12)):
            exponent = 2*(d-1+3) + 10
            size = m ** (clock+1)
            r = (1 << ((m+1)//2)) * size ** (exponent*levels)
            big = 1 << (m-1)
            require(big >= 8*r, "sample scale")
            require(144*(m**clock)**2 * size**2 * r < big, "asymptotic margin")
            count += 1
    return count


def negative(name, expected, run):
    try:
        run()
    except Violation as error:
        if str(error) != expected:
            raise
        print("REJECT", name, "|", expected)
        return
    raise Violation("negative control escaped: " + name)


def main():
    print("PC-12200 | exact finite checks | integers and rational numbers")
    print("PASS projected tree assignments", check_projection())
    print("PASS central decision paths", check_paths())
    print("PASS joint swap distributions", check_orientations())
    print("PASS thinned aggregate cases", check_aggregate())
    print("PASS thinning estimates", check_thinning())
    records = check_recursion()
    print("PASS two-layer paired inputs", len(records))
    print("PASS detector counts", check_detector())
    print("PASS product hybrid measures", check_hybrids(records))
    print("PASS encoding clock placements", check_lengths())
    print("PASS exact signed rows", check_forrelation())
    print("PASS coherent query comparisons", check_coherent())
    print("PASS parameter checks", check_scaling())
    mutations = [
        ("identify live variables", "distinct live variables", check_projection),
        ("union instead of parity", "joint swap law", check_orientations),
        ("AND of witnesses", "aggregate witnesses", check_aggregate),
        ("oversample masks", "avoid old differences", check_thinning),
        ("discard first layer", "intermediate table", check_recursion),
        ("OR of batches", "detector false positives", check_detector),
        ("ignore hybrid cost", "hybrid bound", lambda bad: check_hybrids(records, bad)),
        ("allow self-query", "strictly earlier layer", check_lengths),
        ("accept wrong branch", "decoded label", check_forrelation),
        ("halve address load", "query distance", check_coherent),
    ]
    for name, invariant, check in mutations:
        negative(name, invariant, lambda: check(True))
    print("PASS all 12 check groups and", len(mutations), "expected rejections")
    print("Only finite identities are checked. See proof.md for the asymptotic argument.")


if __name__ == "__main__":
    main()
