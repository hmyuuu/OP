"""Exact finite audits for PC-004586. Python >=3.10, standard library only.

No data inputs, randomized choices, file operations, network or workers.
The analytic estimates and all-size proofs are in proof.md.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Rat
from itertools import combinations, permutations, product
from math import comb, factorial


class Rejected(AssertionError):
    """A mathematical check failed."""


def require(truth, label):
    if not truth:
        raise Rejected(label)


def equal(actual, expected, label):
    require(actual == expected, f"{label}: got {actual}, expected {expected}")


def negative(description, check, expected_failure):
    try:
        check()
    except Rejected as exc:
        if not str(exc).startswith(expected_failure):
            raise
        print("REJECTED |", description)
        return
    raise Rejected("negative control survived: " + description)


def sign(bits):
    return 1 - 2 * (bits.bit_count() & 1)


def apply_bilinear(word, target, source):
    if not (word >> source & 1):
        return None
    left = word ^ (1 << source)
    if left >> target & 1:
        return None
    phase = sign(word & ((1 << source) - 1)) * sign(left & ((1 << target) - 1))
    return left | (1 << target), phase


def sector():
    # Mode 0 tags the mobile particle. Next come the ordered pairs.
    n = 4
    levels = range(1 << n)
    def fock(x):
        return 1 + sum(1 << (1 + 2*i + (x >> i & 1)) for i in range(n))

    for x in levels:
        for i, t, s in product(range(n), range(2), range(2)):
            result = apply_bilinear(fock(x), 1 + 2*i + t, 1 + 2*i + s)
            wanted = (fock(x ^ ((s ^ t) << i)), 1) if (x >> i & 1) == s else None
            equal(result, wanted, "fermionic matrix element")
        for y in levels:
            tensor = 1
            for i in range(n):
                tensor *= ((1, 1), (1, -1))[x >> i & 1][y >> i & 1]
            equal(tensor, sign(x & y), "Walsh tensor product")
            equal(sum(sign(x & z)*sign(z & y) for z in levels),
                  (1 << n) * (x == y), "Walsh involution")
    print("PASS | N=4 sector bilinears and 16-channel reflection")


def check_reflections(bad=False):
    # Rational parameterization of both unit-circle coordinates.
    # The phase derivative is computed independently as Im(R'/R).
    for q, k, ell, t in product((3, 5), (7, 11), (Rat(1, 7), Rat(1, 3)),
                                (Rat(-2, 3), Rat(1), Rat(2), Rat(3, 7))):
        r, c = Rat(q, k), k*k - q*q
        rp = Rat(c, q*k*k)
        co, si = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        u, v = co, r*si
        up, vp = -si*ell/r, rp*si + co*ell
        d, dp = u*u+v*v, 2*(u*up + v*vp)
        re, im = (u*u-v*v)/d, 2*u*v/d
        dr = (2*(u*up-v*vp)-re*dp)/d
        di = (2*(u*vp+v*up)-im*dp)/d
        equal(re*re+im*im, 1, "flux")
        equal(re*di-im*dr, (2*ell+(0 if bad else 2*rp*si*co))/d,
              "reflection derivative")
        equal(k-q-Rat(c, 2*k), Rat(c*c, 2*k*(k+q)**2), "dispersion remainder")
    # Exact inequality behind the uniform growing-time error.
    require(8**75 > 3**75 * 2**106, "uniform exponent")


def features(x, n):
    bits = tuple(x >> i & 1 for i in range(n))
    return bits + tuple(a*b for a, b in combinations(bits, 2))


def histogram(word, d):
    return tuple(word.count(x) for x in range(d))


def project(hist, f):
    return tuple(sum(c*u for c, u in zip(hist, col)) for col in zip(*f))


def radix_key(data, b):
    weight = b ** len(data)
    return sum(d*(weight + b**(len(data)-1-j)) for j, d in enumerate(data))


def certify_radix(b, m, p):
    # All differences, including those not attainable by actual word pairs.
    for vec in product(range(-m, m+1), repeat=p):
        if any(vec):
            require(abs(radix_key(vec, b)) >= 1, "radix separation")


def signed_histograms(n, m, unsigned=False):
    # Transfer recurrence with occupation counts kept as base-(m+1) digits.
    d = 1 << n
    a = tuple((m+1)**i for i in range(d))
    h = [[1 if unsigned else sign(x & y) for y in range(d)] for x in range(d)]
    totals = defaultdict(int)
    for start in range(d):
        paths = {(a[start], start): 1}
        for _ in range(1, m):
            nxt = defaultdict(int)
            for (counts, last), value in paths.items():
                if value:
                    for y in range(d):
                        nxt[counts+a[y], y] += value*h[last][y]
            paths = nxt
        for (counts, last), value in paths.items():
            totals[counts] += value*h[last][start]
    return {tuple(code // t % (m+1) for t in a): v for code, v in totals.items() if v}


def brute_histograms(n, m):
    d = 1 << n
    totals = defaultdict(int)
    for word in product(range(d), repeat=m):
        w = 1
        for i in range(m):
            w *= sign(word[i] & word[i-1])
        totals[histogram(word, d)] += w
    return {h: v for h, v in totals.items() if v}


def path_sums(n, m):
    f = tuple(features(x, n) for x in range(1 << n))
    hist = signed_histograms(n, m)
    if m <= 5:
        equal(hist, brute_histograms(n, m), "direct words vs transfer")
    # F^2=I, tr F=0. Check the total before squaring.
    equal(sum(hist.values()), 0 if m & 1 else (1 << (n*(m//2+1))), "closed paths")
    by_gram, by_integer, by_linear = defaultdict(int), defaultdict(int), defaultdict(int)
    for h, value in hist.items():
        data = project(h, f)
        by_gram[data] += value
        by_linear[data[:n]] += value
        by_integer[radix_key(data, max(n, m)+1)] += value
    def total(mapping):
        return Rat(sum(x*x for x in mapping.values()), 1 << (n*m))
    equal(len(by_gram), len(by_integer), "distinct action count")
    equal(total(by_gram), total(by_integer), "Gram and coded action matching")
    return total(by_gram), total(hist), total(by_linear)


def cycles(m):
    for tail in permutations(range(1, m)):
        if tail[0] < tail[-1]:
            yield (0,) + tail


def edge_bits(m):
    # Every undirected edge has its own bit. Include diagonal loops
    # so that identifying two vertices retains the linear monomial.
    return [[1 << (max(i, j)*(max(i, j)+1)//2+min(i, j))
             for j in range(m)] for i in range(m)]


def graph(word, e):
    ans = 0
    for i, x in enumerate(word):
        ans ^= e[x][word[i-1]]
    return ans


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length()-1
            if i in pivots:
                row ^= pivots[i]
            else:
                pivots[i] = row
                break
    return len(pivots)


def cycle_audit(m):
    e = edge_bits(m)
    labels = tuple(range(m))
    natural = graph(labels, e)
    pairs = list(combinations(labels, 2))
    edges = [(i, j, e[i][j]) for i, j in pairs]
    contracted = {}
    # For every pair construct a separate monomial substitution.
    # Index the nonvanishing images by bits in the original polynomial.
    for i, j in pairs:
        sub = tuple(i if a == j else a for a in labels)
        contracted[i, j] = tuple(e[sub[a]][sub[b]] for a, b in pairs)
    ranks = Counter()
    kinds = Counter()
    repeated = Counter()
    for word in cycles(m):
        delta = natural ^ graph(word, e)
        adj = [0]*m
        active = []
        for index, (i, j, bit) in enumerate(edges):
            if bit & delta:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
                active.append(index)
        r = rank(adj)
        ranks[r] += 1
        if r == 2:
            kinds[tuple(sorted(a.bit_count() for a in adj if a))] += 1
            # Actual sign sum over every binary row.
            equal(sum(sign(sum((z >> i & 1)*(z >> j & 1)
                               for i, j, bit in edges if bit & delta) & 1)
                      for z in range(1 << m)), 1 << (m-1), "rank-two sign")
        if r <= 2:
            for pair, images in contracted.items():
                value = 0
                for idx in active:
                    value ^= images[idx]
                if not value:
                    repeated[pair] += 1
        else:
            # Restriction to a hyperplane loses at most two ranks.
            require(r >= 4 and r % 2 == 0, "alternating rank")
    equal(sum(ranks.values()), factorial(m-1)//2, "cycle count")
    equal(ranks[0], 1, "diagonal cycle")
    equal(kinds, Counter({(2,)*4: m*(m-3)//2, (2,)*4+(4,)*2: m*(m-5)//2}),
          "reconnections")
    for (i, j) in pairs:
        equal(repeated[i, j], 2 if min(j-i, m+i-j) <= 2 else 4, "loop choices")
    return ranks, sum(repeated.values())


def coefficient(m, r2, rep, orient=2, half=Rat(1, 2)):
    equal((orient*m, orient*m*(r2-half*rep)), (2*m, -2*m*m), "SFF coefficients")


def rotate_set(mask, n):
    orbit = set()
    for t, direction in product(range(n), (-1, 1)):
        orbit.add(sum(1 << ((t+direction*i) % n) for i in range(n) if mask >> i & 1))
    return orbit


def four_block():
    # Verify the exceptional orthogonal transformation on every four-bit input.
    success = []
    for z in range(16):
        u = [1-2*(z >> i & 1) for i in range(4)]
        v = [sum(u)//2-a for a in u]
        good = all(abs(a) == 1 for a in v)
        equal(good, z.bit_count() % 2 == 0, "exceptional domain")
        if good:
            success.append(u)
            a, b, c = (z >> i & 1 for i in range(3))
            flip = (a+b+c+a*b+b*c+c*a) % 2
            equal(v, [(-1)**flip*x for x in u], "quadratic complement")
    for u, v in product(success, repeat=2):
        dot = sum(x*y for x, y in zip(u, v))
        require(dot in (-4, 0, 4), "exceptional orthogonal directions")
    for s in (9, 16, 18):
        j = {9: 3, 16: 6, 18: 9}[s]
        require(Rat(2*comb(s, j), 2**s) < Rat(3, 8), "large equal row bound")


def exceptional_audit(m):
    # Truth tables as integer bitsets. Quotient the first cycle by its
    # dihedral symmetry but test every possible order of the second cycle.
    representatives = {}
    for subset in combinations(range(m), 4):
        orbit = rotate_set(sum(1 << i for i in subset), m)
        representatives[min(orbit)] = len(orbit)
    equal(sum(representatives.values()), comb(m, 4), "support orbit cover")
    worst, checked = 0, 0
    for mask, multiplicity in sorted(representatives.items()):
        domain = [z for z in range(1 << m) if (z & mask).bit_count() % 2 == 0]
        image = [z ^ mask if (z & mask).bit_count() == 2 else z for z in domain]
        equal(len(domain), 1 << (m-1), "exceptional success mass")
        def tables(inputs):
            bits = [sum(((z >> i) & 1) << j for j, z in enumerate(inputs))
                    for i in range(m)]
            return [[a & b for b in bits] for a in bits]
        lhs = graph(tuple(range(m)), tables(domain))
        rhs = tables(image)
        for word in cycles(m):
            discrepancy = (lhs ^ graph(word, rhs)).bit_count()
            imbalance = abs(len(domain) - 2*discrepancy)
            worst = max(worst, imbalance)
            checked += multiplicity
    equal(checked, comb(m, 4)*factorial(m-1)//2, "exceptional cycle coverage")
    require(Rat(worst, 1 << m) <= Rat(3, 8), "cubic cancellation")
    return checked, Rat(worst, 1 << m)


def error_bound(n, m):
    d, ell = 1 << n, comb(m, 2)
    j = factorial(m)*comb(m, 4)
    return (Rat(factorial(m)*(2+ell)*(1+comb(ell, 2)), 2*d*d)
            + (2**(2*m*m+1)+j+j*j+j*factorial(m))*Rat(3, 8)**n)


def verify():
    print("PC-004586 | exact finite checks")
    sector()
    check_reflections()
    certify_radix(4, 3, 6)
    print("PASS | 48 reflection identities and 117648 nonzero radix differences")
    four_block()
    f = tuple(features(x, 3) for x in range(8))
    left, right = histogram((0, 3, 5, 6), 8), histogram((7, 4, 2, 1), 8)
    equal(project(left, f), project(right, f), "trade moments")
    require(left != right, "nonpermutation trade")
    print("PASS | four-coordinate transformation, cube bounds and a genuine trade")
    samples = {}
    for m in (4, 5, 9, 10):
        samples[m] = path_sums(3, m)
        gram, perm, _ = samples[m]
        print(f"PASS | N=3 m={m} quadratic={gram} permutation={perm}")
    equal(samples[4][:2], (Rat(3007, 512), Rat(2863, 512)), "direct four-word census")
    require(samples[9][0] < samples[9][1] and samples[10][0] > samples[10][1],
            "signed Gram excess at periods 9 and 10")
    for m in (9, 10):
        ranks, rep = cycle_audit(m)
        coefficient(m, ranks[2], rep)
        print(f"PASS | m={m} cycles={sum(ranks.values())} rank2={ranks[2]} "
              f"identifications={rep} coefficients=({2*m},{-2*m*m})")
    coverage, worst = exceptional_audit(9)
    equal(worst, Rat(3, 8), "sharp exceptional example")
    print(f"PASS | m=9 exceptional support-cycle cases={coverage} max mass={worst}")
    for m in (9, 10, 20, 40):
        n = 25*m*m
        # Compare (4) to D^(-4/3) by cubing. Do not construct B.
        require(error_bound(n, m)**3 * 2**(4*n) < 1, "finite error envelope")
    print("PASS | (4) < D^(-4/3) at N=25*m^2 for m=9,10,20,40")

    print("Negative controls (each must fail its corresponding check)")
    negative("drop the interface impedance derivative", lambda: check_reflections(True),
             "reflection derivative")
    negative("use radix two with digit differences up to three",
             lambda: certify_radix(2, 3, 3), "radix separation")
    negative("erase all Walsh signs",
             lambda: equal(signed_histograms(3, 4, True), brute_histograms(3, 4),
                           "signed transfer"), "signed transfer")
    negative("discard pair occupations",
             lambda: equal(samples[9][2], samples[9][0], "Gram statistic"), "Gram statistic")
    negative("postulate exact permutation matching",
             lambda: equal(samples[9][1], samples[9][0], "Gram statistic"), "Gram statistic")
    negative("omit the reversal multiplicity",
             lambda: coefficient(9, 45, 108, orient=1), "SFF coefficients")
    negative("omit the K(2,4) reconnections",
             lambda: coefficient(9, 27, 108), "SFF coefficients")
    negative("give short loops four orientations",
             lambda: coefficient(9, 45, 4*comb(9, 2)), "SFF coefficients")
    negative("keep duplicate partners at a collision",
             lambda: coefficient(9, 45, 108, half=0), "SFF coefficients")
    negative("improve the exceptional mass bound to one third",
             lambda: require(worst <= Rat(1, 3), "cubic cancellation"), "cubic cancellation")
    print("PASS | all positive checks passed and 10 negative controls rejected")


if __name__ == "__main__":
    verify()
