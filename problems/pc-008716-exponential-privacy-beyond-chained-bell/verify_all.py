#!/usr/bin/env python3
"""Exact, dependency-free certificate checks for PC-8716. Never uses floats."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import comb, factorial

negative = []


class Invalid(Exception):
    pass


def check(test, why):
    if not test:
        raise Invalid(why)


def reject(name, action, reason):
    try:
        action()
    except Invalid as exc:
        check(str(exc) == reason, "control hit an unintended check")
        negative.append(name)
        print("REJECTED", name, "-", reason)
        return
    raise Invalid("accepted negative control " + name)


# Arithmetic in Q(sqrt(3),i). Pairs are real quadratics, nested pairs complex.
Z = (F(0), F(0))
ONE = (F(1), F(0))


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(x, c):
    return c*x[0], c*x[1]


def times(x, y):
    return x[0]*y[0]+3*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def sign(x):
    a, b = x
    if a*b < 0:
        d = a*a-3*b*b
        check(d != 0, "irrationality")
        return (1 if d > 0 else -1) * (1 if a > 0 else -1)
    return int(a+b > 0)-int(a+b < 0)


def cplus(x, y):
    return plus(x[0], y[0]), plus(x[1], y[1])


def cmul(x, y):
    return (plus(times(x[0], y[0]), scale(times(x[1], y[1]), -1)),
            plus(times(x[0], y[1]), times(x[1], y[0])))


def star(x):
    return x[0], scale(x[1], -1)


def csum(xs):
    out = Z, Z
    for x in xs:
        out = cplus(out, x)
    return out


def rsum(xs):
    out = Z
    for x in xs:
        out = plus(out, x)
    return out


SET = ((1, 1), (1, 2), (2, 2), (2, 1))
D = range(3)
PAIRS = tuple(product(D, repeat=2))


def loss(u, a, b):
    return {(1, 1): a < b, (1, 2): b < a, (2, 2): a < b, (2, 1): b <= a}[u]


def quantum(phase=(0, 2, 1, -1), denom=3, noise=F(1, 20)):
    # Unnormalized vectors, shifted Fourier projectors divided by denom.
    root = ((0, F(1, 2)), (F(1, 2), 0))
    roots = [(ONE, Z)]
    for _ in range(12):
        roots.append(cmul(roots[-1], root))
    check(roots[-1] == roots[0] and len(set(roots)) == 12, "root order")
    check(0 < noise < 1, "state weights")
    bases = []
    for direction, shift in zip((1, 1, -1, -1), phase):
        vectors = [[roots[(j*(direction*4*a+shift)) % 12] for j in D] for a in D]
        for a, b in PAIRS:
            gram = csum(cmul(star(vectors[a][j]), vectors[b][j]) for j in D)
            check(gram == (scale(ONE, denom*int(a == b)), Z), "basis normalization")
        bases.append(vectors)
    pure, mixed = {}, {}
    for u in SET:
        x, y = u
        for a, b in PAIRS:
            va, vb = bases[x-1][a], bases[1+y][b]
            # Direct trace sum. Unnormalized rank-one product projector
            # times the two terms of the state, in the |j,k> basis.
            v = {jk: cmul(va[jk[0]], vb[jk[1]]) for jk in PAIRS}
            trace_phi = csum(cmul(v[j, j], star(v[k, k])) for j, k in PAIRS)
            trace_id = csum(cmul(w, star(w)) for w in v.values())
            check(trace_phi[1] == trace_id[1] == Z, "real trace")
            ideal = scale(trace_phi[0], F(1, 3*denom**2))
            white = scale(trace_id[0], F(1, 9*denom**2))
            check(white == (F(1, 9), 0) and sign(ideal) >= 0, "Born rule")
            pure[u, a, b] = ideal
            mixed[u, a, b] = plus(scale(ideal, 1-noise), scale(white, noise))
    scores = []
    for mat in (pure, mixed):
        for u in SET:
            check(rsum(mat[u, a, b] for a, b in PAIRS) == ONE, "unit mass")
            for a in D:
                for side in (0, 1):
                    check(rsum(mat[u, ab[0], ab[1]] for ab in PAIRS if ab[side] == a)
                          == (F(1, 3), 0), "uniform marginal")
        scores.append(scale(rsum(val for (u, a, b), val in mat.items()
                                 if loss(u, a, b)), F(1, 4)))
    p0, p = scores
    check(p0 == (F(11, 36), F(-2, 27)), "ideal loss")
    check(p == plus(scale(p0, 1-noise), (noise*F(5, 12), 0)), "noise loss")
    check(sign(plus(p, (-F(19, 100), 0))) < 0, "completeness gap")
    check(2*(F(1, 5)-F(19, 100))**2 == F(1, 5000), "honest exponent")
    return p0, p


def fmt(q):
    return str(q[0])+" "+str(q[1])+"*sqrt(3)"


# Cycle vertices are ordered B1,A1,B2,A2. Anchor at the least B1 outcome.
def cycles(k):
    perms = tuple(permutations(D, k))
    for seqs in product(perms, repeat=4):
        if seqs[0][0] != min(seqs[0]):
            continue
        yield tuple(seqs[layer][i] for i in range(k) for layer in range(4))


def edges(c):
    for i, value in enumerate(c):
        other = c[(i+1) % len(c)]
        a, b = (other, value) if i % 2 == 0 else (value, other)
        yield SET[i % 4], a, b


def validate_cycle(c):
    k = len(c)//4
    check(all(len(set(c[i::4])) == k for i in range(4)), "cycle simplicity")
    es = tuple(edges(c))
    for side in (0, 1):
        for setting in (1, 2):
            marg = [Counter(ab[side] for v, *ab in es if v == u)
                    for u in SET if u[side] == setting]
            check(marg[0] == marg[1] and len(marg[0]) == k and
                  all(t == 1 for t in marg[0].values()), "cycle marginal")
    count = sum(loss(*e) for e in es)
    check(count >= 1, "cyclic loss")
    # Compare actual edge counts with the binomial step, separating win/loss.
    check(F(4*k-count, 4*k*k) <= F(3, 4), "collision wins")
    check(F(1, k) <= 1, "collision mass")
    return count


def flow_dual(c, corrupt=False):
    # Independently realize a primal split and prefix potential differences
    # in (11) for every public cell of an actual three-cycle, n=1, l=0.
    es = tuple(edges(c))
    k = len(c)//4
    for target, s in product(SET, range(4)):
        coeff = [(-1)**((s & a).bit_count()) if u == target and not loss(u, a, b)
                 else 0 for u, a, b in es]
        avg = F(sum(coeff), len(es))
        phi = [F(0)]
        for ci in coeff:
            phi.append(phi[-1] + ci-avg)
        check(phi[-1] == 0, "closed potential")
        # Each vertex is shared by its incoming and outgoing setting pairs.
        pot = {(i % 4, a): phi[i] for i, a in enumerate(c)}
        if corrupt:
            pot[0, c[0]] += 7
        primal = F(abs(sum(coeff)), k)  # D' = sign(sum c) P
        dual = F(0)
        for i, ci in enumerate(coeff):
            w = pot[(i+1) % 4, c[(i+1) % len(c)]] - pot[i % 4, c[i]]
            dual += abs(ci-w)/k
        check(dual == primal, "primal dual equality")


def bin_tail(n, l):
    return F(sum(comb(n, i)*3**(n-i) for i in range(min(l, n)+1)), 4**n)


def finite_bounds():
    check(sum(loss(u, a, b) for u in SET for a, b in PAIRS) == 15,
          "white cell count")
    check(len(set(tuple(loss((1, 1), a, b) for b in D) for a in D)) == 3,
          "ternary comparison")
    sizes = []
    for k in (1, 2, 3):
        counts = Counter(validate_cycle(c) for c in cycles(k))
        size = sum(counts.values())
        check(size == comb(3, k)**4*factorial(k)**4//k, "cycle enumeration")
        check(min(counts) == 1 and validate_cycle(tuple(i for i in range(k)
                                                       for _ in range(4))) == 1,
              "sharp loss")
        sizes.append(size)
    check(sizes == [81, 648, 432], "cycle totals")
    print("PASS all ternary cycles by k =", sizes, " total =", sum(sizes))
    # log_2(7/6) > 1/5 > log_3(11/9).
    check(F(7, 6)**5 > 2 and F(11, 9)**5 < 3, "cutoff ordering")
    # At p in [1/8,1/4], log2(k) >= 2-8*p_k, including k=3.
    check(3**3 > 2**4, "third vertex above supporting line")
    check(2-8*F(1, 5) == F(2, 5) and
          (2-F(1, 5))/8-F(1, 5) == F(1, 40) and
          2*F(1, 40)**2 == F(1, 800), "smooth rate and tails")
    check((F(15, 16)**4*F(5, 4))**20 < F(1, 2), "security exponent")
    row = [F(1)]
    for n in range(1, 49):
        new = []
        for l in range(n+1):
            same, less = row[min(n-1, l)], row[l-1] if l else F(0)
            val = max(((4*k-1)*same+less)/(4*k*k) for k in (1, 2, 3))
            check(val == bin_tail(n, l), "moment recursion")
            new.append(val)
        row = new
    print("PASS sharp recurrence vs direct binomial for all budgets through n=48")
    print("PASS cutoff, h_3(1/5)=2/5, smoothing exponent 1/800, binomial exponent > 1/100 bits")
    c = (0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2)
    flow_dual(c)
    print("PASS weighted prefix approximation equals feasible bias at all 16 one-round cells")
    reject("repeated cycle vertex", lambda: validate_cycle((0, 0, 0, 0, 0, 1, 1, 1)),
           "cycle simplicity")
    reject("perturbed dual potential", lambda: flow_dual(c, True), "primal dual equality")


# Direct two-round checks, using local memory and two decompositions of one AB law.
def box2(k):
    cs = tuple(edges(tuple(i for i in range(k) for _ in range(4))))
    round_one = {u: [(a, b) for v, a, b in cs if u == v] for u in SET}
    table = {}
    for u in product(SET, repeat=2):
        p = Counter()
        for a, b in round_one[u[0]]:
            for i, j in round_one[u[1]]:
                p[(a, (i+a) % 3), (b, (j+b) % 3)] += F(1, k*k)
        table[u] = p
    return table


def check_tons(table):
    seen = {}
    for u, p in table.items():
        check(sum(p.values()) == 1 and min(p.values()) >= 0, "box probabilities")
        for i, j in product(range(3), repeat=2):
            key = (tuple(x for x, y in u[:i]), tuple(y for x, y in u[:j]))
            law = Counter()
            for (a, b), prob in p.items():
                law[a[:i], b[:j]] += prob
            check(seen.setdefault(key, law) == law, "prefix equality")


def hash_sign(s, x):
    return 1-2*((s & x).bit_count() % 2)


def exact_leverage(rows, bound, tv):
    # Gram-Schmidt without square roots. E |phi_i|^2=1 in the proof.
    length = len(rows[0])
    basis = []
    for row in rows:
        vector = list(row)
        for w, denom in basis:
            coef = F(sum(x*y for x, y in zip(vector, w)), denom)
            vector = [x-coef*y for x, y in zip(vector, w)]
        denom = sum(x*x for x in vector)
        if denom:
            basis.append((vector, denom))
    maximum = [max(abs(row[j]) for row in rows) for j in range(length)]
    check(sum(maximum) == 2*tv*length, "adaptive row supremum")
    score = [sum(F(length*w[j]**2, denom) for w, denom in basis) for j in range(length)]
    check(sum(score) == len(basis)*length, "sum of leverages")
    check(all(sum(x*x for x in row) <= length*bound for row in rows), "row norm")
    check(all(x*x <= bound*tau for x, tau in zip(maximum, score)), "leverage bound")
    check(4*tv**2 <= len(basis)*bound, "rank bound")
    return len(basis)


def check_hash(n, broken=False):
    size = 3**n
    seeds = range(1 << (size-1).bit_length())
    for i in range(size):
        for j in range(i+1):
            if broken:
                value = len(seeds)
            else:
                value = sum(hash_sign(s, i)*hash_sign(s, j) for s in seeds)
            check(value == len(seeds)*int(i == j), "hash orthogonality")


def raw(table, u, budget):
    out = Counter()
    for (a, b), prob in table[u].items():
        if sum(loss(*triple) for triple in zip(u, a, b)) <= budget:
            out[3*a[0]+a[1]] += prob
    return out


def check_memory():
    components = [box2(i) for i in (1, 2, 3)]
    # Local deterministic component. Each party repeats its first response.
    for u in components[0]:
        x, y = u[0]
        components[0][u] = {((x-1,)*2, (4-2*y,)*2): F(1)}
    for table in components:
        check_tons(table)
    # A deliberate future dependence, with each complete-input law normalized.
    bad = {u: (components[0][u] if u[1][0] == 1 else components[1][u])
           for u in components[0]}
    reject("future-dependent first output", lambda: check_tons(bad), "prefix equality")
    # Two binary coarse grainings of the component index.
    channels = [((1, 0), (0, 1), (0, 1)), ((1, 0), (1, 0), (0, 1))]
    seeds = range(16)
    for budget in range(3):
        total, pair_total = F(0), F(0)
        used = set()
        responses = [[] for _ in range(8)]
        for u in components[0]:
            raw_laws = [raw(table, u, budget) for table in components]
            parents = []
            for channel in channels:
                joint = [Counter(), Counter()]
                for i, law in enumerate(raw_laws):
                    for x, mass in law.items():
                        for e in range(2):
                            joint[e][x] += mass*F(channel[i][e], 3)
                parents.append(joint)
            check(parents[0][0]+parents[0][1] == parents[1][0]+parents[1][1],
                  "common marginal")
            for i, law in enumerate(raw_laws):
                squares = sum((p*p for p in law.values()), F(0))
                pair_total += squares/3
                check(sum(sum(mass*hash_sign(s, x) for x, mass in law.items())**2
                          for s in seeds) == 16*squares, "Parseval")
            for s in seeds:
                scores = []
                for j, parent in enumerate(parents):
                    obs = [sum(mass*hash_sign(s, x) for x, mass in law.items())
                           for law in parent]
                    scores.append(sum(map(abs, obs)))
                    for i, (a, b) in enumerate(product((-1, 1), repeat=2)):
                        responses[4*j+i].append(a*obs[0]+b*obs[1])
                    # Direct TV on the subnormalized accepted probabilities.
                    tv = F(0)
                    for law in parent:
                        for sign_value in (-1, 1):
                            cell = sum(mass for x, mass in law.items()
                                       if hash_sign(s, x) == sign_value)
                            tv += abs(cell - sum(law.values(), F(0))/2)/2
                    check(tv*2 == scores[-1], "TV factor")
                if scores[0] != scores[1]:
                    used.add(scores.index(max(scores)))
                total += max(scores)
        delta = total / (2*16*16)
        check(pair_total/16 <= bin_tail(2, budget), "memory collision bound")
        check(4*delta**2 <= 2*bin_tail(2, budget), "adaptive public choices")
        rank = exact_leverage(responses, bin_tail(2, budget), delta)
        if budget == 0:
            check(used == {0, 1}, "both parents strictly optimal somewhere")
            print("PASS two-round local memory, every prefix, adaptive two-parent TV =", delta)
            print("PASS exact response rank =", rank, "and pointwise leverage bounds")
            reject("false response norm", lambda: exact_leverage(responses, F(0), delta),
                   "row norm")
    # Fractional routing with both variables. Compute all three costs from scratch.
    pi = {(u, s): (F(3, 4), F(1, 4)) if u == s else (F(1, 4), F(3, 4))
          for u, s in product(range(2), repeat=2)}
    m = sum(max(p[j] for p in pi.values()) for j in range(2))
    b = sum(max(sum(pi[u, s][j] for s in range(2))/2 for u in range(2))
            for j in range(2))
    g = max(sum(max(pi[u, s][j] for s in range(2)) for j in range(2))
            for u in range(2))
    check((m, b, g) == (F(3, 2), 1, F(3, 2)), "fractional costs")


def gfprod(a, b):
    # Binary polynomial basis, reduced modulo X^4 + X + 1.
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 19
    return result


def moment_hash(degree):
    check(all({gfprod(a, b) for b in range(16)} == set(range(16))
              for a in range(1, 16)), "field multiplication")
    # Row of the binary coefficient-to-output map. Exhaust independence by XOR.
    rows = []
    for x in range(9):
        row = 0
        power = 1
        for i in range(degree+1):
            for j in range(4):
                row |= (gfprod(power, 1 << j) & 1) << (4*i+j)
            power = gfprod(power, x)
        rows.append(row)
    for r in range(1, 5):
        for group in combinations(rows, r):
            total = 0
            for x in group:
                total ^= x
            check(total != 0, "four-wise independence")
    # Test all coefficient seeds for one subprobability with rational masses.
    weights = range(1, 10)
    size = 1 << (4*(degree+1))
    moment = sum(sum(w*hash_sign(seed, row) for w, row in zip(weights, rows))**4
                 for seed in range(size))
    check(moment == size*(3*sum(w*w for w in weights)**2-2*sum(w**4 for w in weights)),
          "fourth moment")


def rectangles(broken):
    # Complete small example of the rectangle -> exceptional row implication.
    table = [[1 if broken else hash_sign(i, j) for j in range(4)] for i in range(4)]
    for cols in combinations(range(4), 2):
        means = [F(sum(row[j] for j in cols), 2) for row in table]
        for rows in combinations(range(4), 3):
            check(abs(sum(means[i] for i in rows)) <= 2, "rectangle threshold")
        for direction in (-1, 1):
            check(sum(direction*x > F(2, 3) for x in means) < 3, "exception count")


def main():
    print("PC-8716 | exact certificate checks")
    p0, p = quantum()
    print("PASS state, all projectors and 36 probabilities per behavior")
    print("pure loss =", fmt(p0))
    print("5% noise loss =", fmt(p), "< 19/100")
    reject("wrong phase", lambda: quantum(phase=(0, 2, 1, 1)), "ideal loss")
    reject("wrong normalization", lambda: quantum(denom=4), "basis normalization")
    reject("over-noisy state", lambda: quantum(noise=F(1, 2)), "completeness gap")
    finite_bounds()
    for n in range(1, 5):
        check_hash(n)
    reject("constant hash", lambda: check_hash(2, True), "hash orthogonality")
    check_memory()
    moment_hash(3)
    reject("linear instead of cubic polynomial", lambda: moment_hash(1),
           "four-wise independence")
    rectangles(False)
    reject("constant sign table", lambda: rectangles(True), "rectangle threshold")
    check(len(negative) == 10, "negative control count")
    print("PASS hash identities, fractional routing, GF(16) moments and rectangle check")
    print("PASS all checks with", len(negative), "expected rejections")


if __name__ == "__main__":
    main()

