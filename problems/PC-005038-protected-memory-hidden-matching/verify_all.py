"""Exact finite checks for the seven-qubit one-way Hidden Matching test.
Python 3.8+ standard library. No data files, network, random sampling or workers.
"""
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb

if not __debug__:
    raise SystemExit("Refusing optimized Python (-O / -OO)")


def require(test, message):
    if not test:
        raise ValueError(message)


def negative(label, check):
    try:
        check()
    except ValueError as exc:
        print("Negative control rejected:", label, "-", exc)
    else:
        raise ValueError("Negative control passed: " + label)


def wt(x):
    return bin(x).count("1")


def dot(a, b):
    return wt(a & b) % 2


def xor(items):
    value = 0
    for item in items:
        value ^= item
    return value


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def require_disjoint(layer):
    seen = 0
    for mask in layer:
        require(not (mask & seen), "overlapping gates in one tick")
        seen |= mask


G = (11, 21, 38, 71)
H = (89, 106, 116)
LOG = tuple(sum(dot(z, row) << j for j, row in enumerate(G))
            for z in range(128))
ZMASK = tuple(xor(row for j, row in enumerate(G) if u >> j & 1)
              for u in range(16))
REP = tuple(min((z for z in range(128) if LOG[z] == a), key=lambda z: (wt(z), z))
            for a in range(16))
SYND = tuple(sum(dot(z, row) << j for j, row in enumerate(H))
             for z in range(128))
SINGLE = (0,) + tuple(1 << i for i in range(7))
CORR = {SYND[z]: z for z in SINGLE}
TRIPLES = [(7, 56), (11, 52), (19, 44), (35, 76), (67, 28), (13, 82),
           (21, 74), (37, 88), (69, 42), (25, 98), (41, 84), (73, 50),
           (49, 70), (81, 38), (97, 14), (22, 104), (26, 100), (112,)]
PAIRS = [tuple((1 << ((i-j) % 7)) | (1 << ((i+j) % 7)) for j in (1, 2, 3))
         for i in range(7)]
SCHEDULE = [SINGLE[1:]] + PAIRS + TRIPLES
MON = [s for s in range(1, 15)]  # all nonempty proper subsets of four bits


def check_code():
    require(rank(G) == 4 and rank(H) == 3 and all(LOG[h] == 0 for h in H),
            "code ranks or kernel")
    require(set(CORR) == set(range(8)), "ambiguous syndrome")
    require(all(wt(h) == 4 for h in H), "X check weight")
    require(max(map(wt, REP)) == 3, "X representative weight")
    require(max(map(wt, ZMASK[1:15])) == 4 and ZMASK[15] == 127, "Z check weight")
    require(all(dot(u, LOG[z]) == dot(ZMASK[u], z) for z in range(128)
                for u in range(16)), "Z mask")
    require(Counter(LOG) == Counter({i: 8 for i in range(16)}), "cosets")
    columns = [sum(((v & s) == s) << j for j, s in enumerate(MON)) for v in range(16)]
    require(columns[0] == xor(columns) == 0 and rank(columns) == 14, "input space")
    chars = {columns[i] ^ columns[j] for i, j in combinations(range(16), 2)}
    require(0 not in chars and len(chars) == 120, "pair characters")
    print("Input dimension 14, distinct pair characters 120; G/H ranks 4/3; 8 syndromes")


def anf(table):
    # In-place subset transform over F_2. Output bit s selects monomial s.
    v = list(table)
    for i in range(7):
        for s in range(128):
            if s >> i & 1:
                v[s] ^= v[s ^ (1 << i)]
    return sum(x << i for i, x in enumerate(v))


def check_compiler():
    for layer in SCHEDULE:
        require_disjoint(layer)
    require(sorted(i for layer in SCHEDULE for i in layer) ==
            [i for i in range(128) if 1 <= wt(i) <= 3], "incomplete schedule")
    basis = [anf([(v & s) == s for v in LOG]) for s in MON]
    vals = [sum(((s & z) == s) << z for z in range(128)) for s in range(128)]
    for s, coeff in zip(MON, basis):
        require(all(wt(i) <= wt(s) for i in range(128) if coeff >> i & 1), "degree")
        require(xor(vals[i] for i in range(128) if coeff >> i & 1) ==
                sum(((v & s) == s) << z for z, v in enumerate(LOG)), "phase action")
    layers = [sum(1 << s for s in range(128) if wt(s) == d) for d in (1, 2, 3)]
    max_counts = [0, 0, 0]
    hist = Counter()
    for inp in range(1 << 14):
        coeff = xor(b for i, b in enumerate(basis) if inp >> i & 1)
        counts = [wt(coeff & mask) for mask in layers]
        max_counts = list(map(max, zip(max_counts, counts)))
        hist[counts[-1]] += 1
    require(max_counts == [7, 21, 28], "physical maxima")
    print("Compiler 16384 inputs; physical Z/CZ/CCZ maxima", max_counts,
          "in", len(SCHEDULE), "ticks; CCZ histogram", sorted(hist.items()))


def halves(u):
    # Nonzero cosets modulo <u>, never measure mask 15.
    forms = sorted({min(l for l in (w, w ^ u) if l != 15)
                    for w in range(1, 16) if w != u})
    require(len(forms) == 7 and max(forms) <= 14, "second cut")
    for w in forms:
        directions = [a for a in range(1, 16) if dot(u, a) == dot(w, a) == 0]
        require(len(directions) == 3, "direction count")
        for a0, a1 in permutations(directions, 2):
            yield w, a0, a1


def check_matchings():
    edge_hist = Counter()
    count = 0
    for u in range(1, 15):
        options = list(halves(u))
        require(len(options) == 42, "option count")
        sides = []
        for b in range(2):
            rows = []
            for w, a0, a1 in options:
                for a in (a0, a1):
                    require(dot(ZMASK[u], REP[a]) == dot(ZMASK[w], REP[a]) == 0,
                            "noncommuting measurement")
                vs = [v for v in range(16) if dot(u, v) == b]
                pairs = [(v, v ^ (a0, a1)[dot(w, v)]) for v in vs]
                require(all((j, i) in pairs and i != j for i, j in pairs), "bad involution")
                rows.append(tuple((i, j) for i, j in pairs if i < j))
            require(len(set(rows)) == 42, "half multiplicity")
            sides.append(rows)
        for left in sides[0]:
            for right in sides[1]:
                edges = left + right
                require(len(edges) == 8 and len({v for e in edges for v in e}) == 16,
                        "incomplete matching")
                edge_hist.update(edges)
                count += 1
    require(count == 24696 and len(edge_hist) == 120 and
            F(max(edge_hist.values()), count) == F(1, 14), "edge probabilities")
    print("Matching descriptions", count, "edge multiplicities", sorted(Counter(edge_hist.values()).items()))
    return count


def partitions(vertices):
    if not vertices:
        yield ()
        return
    for k in range(1, min(len(vertices), 4) + 1):
        for extra in combinations(vertices[1:], k-1):
            group = (vertices[0],) + extra
            for rest in partitions(tuple(i for i in vertices if i not in group)):
                yield (group,) + rest


def half_minima():
    # Independent 3-dimensional realization, including every allowed coloring.
    ms = set()
    for w in range(1, 8):
        for a, b in permutations([v for v in range(1, 8) if not dot(v, w)], 2):
            ms.add(sum(1 << (8*i+j) for i in range(8)
                       for j in [i ^ (a, b)[dot(i, w)]] if i < j))
    require(len(ms) == 42, "half matching count")
    counts = Counter()
    low = {j: 42 for j in range(1, 5)}
    for parts in partitions(tuple(range(8))):
        k = max(map(len, parts))
        forbidden = sum(1 << (8*i+j) for group in parts for i, j in combinations(group, 2))
        low[k] = min(low[k], sum((m & forbidden) == 0 for m in ms))
        counts[k] += 1
    require(list(low.values()) == [42, 23, 14, 9], "half avoidance")
    print("Half partitions", sum(counts.values()), "minima by largest class", list(low.values()))
    return low


def valid_cuts():
    result = {}
    for k in range(5, 9):
        minimum = min(sum(k-4 <= sum(dot(u, v) for v in group) <= 4
                          for u in range(1, 15)) for group in combinations(range(16), k))
        result[k] = minimum
    require(list(result.values()) == [13, 12, 8, 4], "split counts")
    print("Minimum usable first cuts for k=5..8", list(result.values()))
    return result


def sizes(total, cap):
    if not total:
        yield ()
    for k in range(1, min(total, cap)+1):
        for rest in sizes(total-k, k):
            yield (k,) + rest


def classical_bound():
    low = half_minima()
    good = valid_cuts()
    ratios = []
    for parts in sizes(16, 16):
        r = 16 - len(parts) - int(all(i % 2 == 0 for i in parts))
        if r >= 8:
            continue
        k = parts[0]
        if k <= 4:
            avoidance = 1 - F(sum(comb(i, 2) for i in parts), 14)
        else:
            require(k <= 8 and parts[1] <= 4, "oversized second component")
            other = 3 if k <= 6 and r <= 5 else 4
            if other == 3:
                require(parts[1] <= 3, "second largest class")
            avoidance = F(good[k] * low[4] * low[other], 14 * 42**2)
        ratios.append((avoidance / (8-r), parts))
    alpha, worst = min(ratios)
    require(alpha == F(9, 686), "rank coefficient")
    print("Rank cases", len(ratios), "alpha", alpha, "limiting shape", worst)
    return alpha


def quantum_bound():
    for r in range(7):
        dim = max((1 << (s-1)) // s for s in range(1, r+2))
        require(dim <= 9, "six-qubit dimension")
    require(8*16 == 128, "seven-qubit packing")
    require(F(8, 14) < F(4, 5)**2, "quantum Cauchy bound")
    require(F(9, 10) + F(2*6*28, 10000) < F(999, 1000), "noisy dimension gap")
    print("At most 6 protected carriers: dimension <= 9; ideal success < 9/10")
    bounds = [F(7*((1 << q)//(q+1)-1), 5*(2*q+1)) for q in range(7)]
    margin = 2*(F(999, 1000)-F(2*6*28, 10000))-1
    require(F(1, 14) <= F(7, 75) and max(bounds) == F(56, 65) < margin**2
            and margin > 0, "family converse")
    print("All family cases q=0..6: squared positive bias <=", max(bounds))
    small = [0, 1, 2, 4, 8, 15]
    require({u ^ v for u, v in combinations(small, 2)} == set(range(1, 16)),
            "single-shift comparison")


def check_rounds(rounds=3):
    # Relative to the ideal X eigenvalue. Inject a fault at every inter-tick gap,
    # including before the first measurement, or into a single report.
    length = 4*rounds
    trials = 0
    faults = [('none', -1, 0)]
    faults += [('data', t, 1 << j) for t in range(length+1) for j in range(7)]
    faults += [('report', t, 0) for t in range(length)]
    for tmask in REP[1:]:
        for kind, t, z in faults:
            errors = 0
            for b in range(rounds):
                out = []
                for i, mask in enumerate((*H, tmask)):
                    tick = 4*b+i
                    out.append(int(kind == 'report' and tick == t) ^
                               int(tick >= t and dot(z, mask)))
                correction = CORR[out[0]+2*out[1]+4*out[2]]
                errors += out[3] ^ dot(tmask, correction)
            require(2*errors < rounds, "a single fault defeats round decoding")
            trials += 1
    for bit in (0, 1):
        for t in range(3):
            require((sum(bit ^ (i == t) for i in range(3)) >= 2) == bit, "Z vote")
    print("X decoder cases including single faults", trials, "; Z vote checked")


def cdf(n, k, p):
    # Evaluate small lower tails with just one exponentiation pair.
    a = p.numerator
    b = p.denominator - a
    return F(pow(b, n-k)*sum(comb(n, j)*pow(a, j)*pow(b, k-j)
                            for j in range(k+1)), pow(a+b, n))


def upper_decimal(p, digits=10):
    x = -(-p.numerator * 10**digits // p.denominator)
    return str(x // 10**digits) + "." + str(x % 10**digits).zfill(digits)


def budgets(count, alpha):
    ticks = 1 + len(SCHEDULE) + 1 + 6 + 12 + 3
    loc = 7*ticks + 6 + 12 + 21
    require((ticks, loc) == (49, 382), "tick budget")
    # Upper envelope for ordinary faults, plus a union bound for rare arbitrary faults.
    eps_exact = 1 - cdf(loc, 1, F(1, 10000)) + F(loc, 10**7)
    eps = F(3, 4000)
    require(eps_exact < eps, "physical failure bound")
    reject = (1 - F(count, 1 << 15))**24
    require(reject < F(1, 1 << 48), "sampler timeout")
    lo = cdf(256, 6, (1-eps)/8)
    hi = comb(256, 7)*eps**7
    delta = lo + hi
    require(delta < F(8, 10**9), "reproduction threshold")
    print("Ticks", ticks, "locations", loc, "one-shot error <=", upper_decimal(eps_exact, 13), "<", eps)
    require(reject < F(1, 10**12), "abort allowance")
    print("Observable decision error <=", upper_decimal(delta, 12))
    for label, copies, verifier, n, k, seconds in [
            ('classical check', 1, 0, 4096, 11, 5),
            ('independent reproduction', 1, 256, 4096, 11, 1080),
            ('reciprocal reproduction', 2, 256, 10000, 28, 5400)]:
        de = F(8, 10**9) if verifier else 0
        h = copies*(eps + de + F(1, 10**12))
        c = alpha*(1-F(1, 2**copies))/copies - copies*de
        hfail = 1 - cdf(n, k, h)
        cpass = cdf(n, k, c)
        require(h < F(copies, 1000) and c > h, "pointwise gap")
        require(max(hfail, cpass) < F(1, 1000), "run error")
        shots = n * copies * (1 + verifier)
        require(F(1, 2)+F(shots, 1000) <= seconds, "deadline")
        print(label, "shots", shots, "logical/physical CCZ <=", 4*shots, 28*shots,
              "deadline(s)", seconds)
        print("  honest rejection <=", upper_decimal(hfail),
              "classical acceptance <=", upper_decimal(cpass))


def main():
    check_code()
    check_compiler()
    n = check_matchings()
    alpha = classical_bound()
    quantum_bound()
    check_rounds()
    budgets(n, alpha)
    negative("one X round", lambda: check_rounds(1))
    negative("colliding CCZ pair", lambda: require_disjoint((7, 11)))
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
