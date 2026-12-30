"""PC-14517. Deterministic finite checks for proof.md, using exact integers and rationals."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial


class Mismatch(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Mismatch(label)


def swap(x, i, j):
    y = list(x)
    y[i], y[j] = y[j], y[i]
    return tuple(y)


def valid(x):
    # Consecutive triples are the blocks. Every vertex pair has multiplicity <= 1.
    seen = set()
    for i in range(0, len(x), 3):
        for a, b in combinations(x[i:i + 3], 2):
            pair = (min(a, b), max(a, b))
            if a == b or pair in seen:
                return False
            seen.add(pair)
    return True


def pairings(indices):
    if not indices:
        yield ()
        return
    for j in range(1, len(indices)):
        for rest in pairings(indices[1:j] + indices[j + 1:]):
            yield ((indices[0], indices[j]),) + rest


def falling(n, j):
    return factorial(n) // factorial(n - j)


def configurations(mut=""):
    # n=6, d=2, k=3. Pair the slots occupied by each vertex, forgetting vertex names.
    totals = [0, 0]
    num = good = 0
    for pairs in pairings(tuple(range(12))):
        num += 1
        mult = Counter((i // 3, j // 3) for i, j in pairs)
        two = sum(v for (i, j), v in mult.items() if i == j)
        four = sum(comb(v, 2) for (i, j), v in mult.items() if i != j)
        totals[0] += two
        totals[1] += four
        x = [0] * 12
        for label, (i, j) in enumerate(pairs):
            x[i] = x[j] = label
        verdict = two == 0 and (mut == "skip4" or four == 0)
        check(valid(x) == verdict, "cycle test")
        good += verdict
    check(num * factorial(6) * 2**6 == factorial(12), "presentation count")
    check(good == factorial(3)**4, "dual K4 count")
    for ell in (1, 2):
        numerator = falling(6, ell) * falling(4, ell) * (2 * 6)**ell
        denominator = (ell if mut == "orient" else 2 * ell) * falling(12, 2 * ell)
        check(Q(totals[ell - 1], num) == Q(numerator, denominator), "cycle mean")
    return f"slot pairings={num}, valid={good}, cycle sums={totals}"


BASE = (0, 1, 2, 0, 3, 4, 1, 3, 5, 2, 4, 5)


def flips(x, pairs):
    answer = [x]
    for i, j in pairs:
        answer += [swap(y, i, j) for y in answer]
    return answer


def cubes(mut=""):
    x = BASE
    legal = [e for e in combinations(range(12), 2) if valid(swap(x, *e))]
    conflicts = full = 0
    # All disjoint legal pairs, then every candidate matching of three legal flips.
    for e, f in combinations(legal, 2):
        if len(set(e + f)) == 4:
            conflicts += not valid(swap(swap(x, *e), *f))
    check(conflicts == (0 if mut == "single" else 24), "joint validity")
    for e, f, g in combinations(legal, 3):
        if len(set(e + f + g)) == 6 and all(map(valid, flips(x, (e, f, g)))):
            full += 1
    check(len(legal) == 30 and full > 0, "nonempty cube count")
    # In two disjoint copies, every cross-component second pair is distant
    # after a legal first flip inside copy one. Check all four corners.
    yy = x + tuple(i + 6 for i in x)
    count = 0
    for e in legal:
        for i, j in product(range(12), range(12, 24)):
            if i not in e:
                check(all(map(valid, flips(yy, (e, (i, j))))), "safe extension")
                count += 1
    # An actual degree-2 function of the labelled slots on a valid 4-cube.
    cube = flips(x, ((0, 1), (3, 4), (6, 7), (9, 10)))
    check(all(map(valid, cube)), "Walsh cube")
    f = [int(y[0] == 0) * int(y[3] == 0) + 2 * int(y[6] == 1) - int(y[9] == 2)
         for y in cube]
    coefficients = []
    for mask in range(16):
        coefficients.append(Q(sum(v * (-1)**bin(mask & i).count("1")
                                  for i, v in enumerate(f)), 16))
    energy = Q(sum((f[i] - f[i ^ (1 << j)])**2 for i in range(16)
                   for j in range(4)), 16)
    mass = Q(sum(v*v for v in f), 16)
    weighted = sum(bin(i).count("1") * a*a for i, a in enumerate(coefficients))
    check(sum(a*a for a in coefficients) == mass, "Parseval")
    check(energy == (2 if mut == "walsh" else 4) * weighted, "Walsh energy")
    check(energy <= 8 * mass and all(not a for i, a in enumerate(coefficients)
                                   if bin(i).count("1") > 2), "degree support")
    return f"legal flips={len(legal)}, pair conflicts={conflicts}, good triples={full}, distant extensions={count}, energy={energy}"


def coupling(mut=""):
    n = 5
    x = tuple(range(n))
    cases = 0
    # Simultaneous relabelling of cards reduces every starting pair to X=id.
    for y in permutations(x):
        pi = [y.index(v) for v in x]
        mismatch = {i for i in x if x[i] != y[i]}
        after = Counter()
        drops = 0
        for i, j in product(x, repeat=2):
            u = swap(x, i, j)
            v = swap(y, i, j if mut == "parallel" else pi[j])
            after[v] += 1
            distance = sum(a != b for a, b in zip(u, v))
            check(distance <= len(mismatch), "coupled monotonicity")
            if i in mismatch and (mut == "one" or j in mismatch):
                check(distance < len(mismatch), "coupled drop")
            drops += distance < len(mismatch)
            cases += 1
        check(drops >= len(mismatch)**2, "drop probability")
        check(after == Counter(swap(y, i, j) for i, j in product(x, repeat=2)),
              "second marginal")
    return f"permutation coupling transitions={cases}"


def partitions(mut=""):
    # Two k=3 partitions. Enumerate i.i.d. labels, condition on a prescribed type,
    # and test every avoidance list for (9). The second trial repeats the blocks.
    first = ((0, 1, 2), (3, 4, 5))
    sets = ({0, 1}, {1, 2})
    z = Q(2, 5)
    B = 3
    check(2*B*z**3 <= Q(1, 2), "dependency regime")
    answers = []
    for second in (((0, 1, 3), (2, 4, 5)), first):
        blocks = first + second
        counts = Counter()
        for labels in product(range(5), repeat=6):
            mask = 0
            for i, block in enumerate(blocks):
                values = {labels[j] for j in block}
                if values <= sets[i // 2] and (i < 2 or mut == "fresh" or values - sets[0]):
                    mask |= 1 << i
            counts[mask] += 1
        total = sum(counts.values())
        for i in range(4):
            qi = z**3 - (Q(0) if i < 2 else Q(1, 5)**3)
            for j in range(i):
                joint = sum(v for mask, v in counts.items() if mask >> i & mask >> j & 1)
                if blocks[i] == blocks[j]:
                    check(joint == 0, "repeated block")
                elif set(blocks[i]) & set(blocks[j]):
                    check(Q(joint, total) <= z**4, "partial overlap")
            for absent in range(16):
                if absent >> i & 1:
                    continue
                denom = sum(v for mask, v in counts.items() if not mask & absent)
                numer = sum(v for mask, v in counts.items()
                            if not mask & absent and mask >> i & 1)
                conditional = Q(numer, denom)
                if not absent:
                    check(conditional == qi, "fresh mass")
                check(qi - 2*B*z**4 <= conditional <= 2*qi, "avoidance bound")
        answers.append(counts[0])
    # Nonuniform type (2,2,1,1). Compare fixed counts to random placement
    # and verify directly that the empirical type is a mode.
    labels = (0, 0, 1, 1, 2, 3)
    freq = [Q(labels.count(i), 6) for i in range(4)]
    law = Counter()
    for word in product(range(4), repeat=6):
        mass = Q(1)
        for i in word:
            mass *= freq[i]
        law[tuple(word.count(i) for i in range(4))] += mass
    check(law[(2, 2, 1, 1)] == max(law.values()) >= Q(1, 7**4), "type mode")
    check(len(set(permutations(labels))) == 180, "color placement")
    return f"two partitions, each 15625 words, avoidance counts={answers}, type mass={max(law.values())}"


def endpoint(mut=""):
    # Exact transient slot law after 4N lazy steps for a marked subset.
    n, m = 9, 3
    a = frozenset(range(m))
    states = [frozenset(s) for s in combinations(range(n), m)]
    kernel = {}
    for s in states:
        row = Counter({s: n*n})
        for i, j in product(range(n), repeat=2):
            row[s ^ {i, j} if (i in s) != (j in s) else s] += 1
        check(sum(row.values()) == 2*n*n, "slot normalization")
        kernel[s] = row
    weights = {a: 1}
    for _ in range(4*n):
        next_weights = Counter()
        for s, value in weights.items():
            for t, coefficient in kernel[s].items():
                next_weights[t] += coefficient * value
        weights = next_weights
    denominator = (2*n*n)**(4*n)
    check(sum(weights.values()) == denominator, "transient mass")
    mean = Q(sum(len(s & a)*v for s, v in weights.items()), denominator)
    multiplier = 1 - Q(2 if mut == "lazy" else 1, n)
    check(mean == m * (Q(m, n) + (1-Q(m, n))*multiplier**(4*n)), "overlap decay")
    for z in range(m+1):
        group = [v for s, v in weights.items() if len(s & a) == z]
        check(len(set(group)) == 1 and len(group) == comb(m, z)*comb(n-m, m-z),
              "conditional slot symmetry")
    return f"endpoint states={len(states)}, lazy steps={4*n}, all overlap classes uniform"


def trace(mut=""):
    # A nonuniform reversible walk, success boundary G={0,1,2}, interior {3,4}.
    weights = ((9, 1, 0, 2, 1),
               (1, 8, 1, 1, 1),
               (0, 1, 7, 0, 3),
               (2, 1, 0, 6, 2),
               (1, 1, 3, 2, 9))
    n = len(weights)
    g, interior = range(3), (3, 4)
    rows = [sum(row) for row in weights]
    pi = [Q(s, sum(rows)) for s in rows]
    p = sum(pi[i] for i in g)
    P = [[Q(v, s) for v in row] for row, s in zip(weights, rows)]
    a, b = 1-P[3][3], -P[3][4]
    c, d = -P[4][3], 1-P[4][4]

    def solve(x, y):
        return ((x*d-y*b)/(a*d-b*c), (a*y-c*x)/(a*d-b*c))

    hit = [solve(P[3][j], P[4][j]) for j in g]
    times = solve(1, 1)
    duration = [1 + sum(P[i][u] * times[u-3] for u in interior) for i in g]
    check(sum(pi[i] * duration[i] for i in g) == 1, "return time")
    R = [[P[i][j] + sum(P[i][u] * hit[j][u-3] for u in interior)
          for j in g] for i in g]
    if mut == "trace":
        R[0][2] = P[0][2]
    check(all(sum(row) == 1 for row in R), "trace mass")
    check(all(pi[i]*R[i][j] == pi[j]*R[j][i] for i, j in product(g, repeat=2)),
          "trace reversibility")

    def energy(kernel, vals):
        return sum(pi[i]*v*(vals[i]-vals[j])**2 for i, row in enumerate(kernel)
                   for j, v in enumerate(row))

    checked = 0
    for f in product(range(3), repeat=n):
        harmonic = f[:3] + tuple(sum(hit[i][u]*f[i] for i in g) for u in (0, 1))
        check(energy(R, f) == energy(P, harmonic) <= energy(P, f), "trace energy")
        checked += 1
    f = (0, 1, 2, 0, 1)
    # Keep only returns in <=2 steps and squared change <=1.
    kept = [[(P[i][j] + sum(P[i][u]*P[u][j] for u in interior))
             * int(abs(f[i]-f[j]) <= 1) for j in g] for i in g]
    v = [Q(1) for _ in g]
    for step in range(1, 11):
        v = [sum(kept[i][j]*v[j] for j in g) for i in g]
        mass = sum(pi[i]*v[i] for i in g)
        if step == 1:
            kappa = mass/p
            check(p-mass <= Q(1, 2) + energy(P, f), "return cost")
        if step % 2 == 0:
            check(mass >= p*kappa**step, "even powers")
    return f"trace vectors={checked}, success mass={p}, retained mean={kappa}"


def lift(mut=""):
    # Output bits have laws (3/4,1/4) and (1/4,3/4). Maximal equality coupling.
    pi = (Q(3, 8), Q(1, 8), Q(1, 8), Q(3, 8))
    nu = ((Q(1, 4), Q(1, 2)), (Q(0), Q(1, 4)))
    K = [[Q(0) for j in range(4)] for i in range(4)]
    for i in range(4):
        x, u = divmod(i, 2)
        K[i][i] = Q(3, 4)
        for v in range(2):
            j = 2*(1-x)+v
            joint = nu[u][v] if x == 0 or mut == "reverse" else nu[v][u]
            K[i][j] = Q(1, 4)*joint/(2*pi[i])
        check(sum(K[i]) == 1 and sum(K[i][2*(1-x):2*(1-x)+2]) == Q(1, 4),
              "lift marginal")
    check(all(pi[i]*K[i][j] == pi[j]*K[j][i] for i, j in product(range(4), repeat=2)),
          "lift reversibility")
    cost = sum(pi[i]*K[i][j]*((i % 2)-(j % 2))**2 for i, j in product(range(4), repeat=2))
    check(cost == Q(1, 4)*abs(Q(3, 4)-Q(1, 4)), "lift cost")
    return f"lifted states=4, stationary switch cost={cost}"


def restrictions(mut=""):
    # Free=-1. An ordered width-two DNF with both literal signs.
    terms = (((0, 1), (1, 1)), ((1, 0), (2, 1)), ((0, 0), (3, 0)),
             ((2, 0), (4, 1)), ((3, 1), (5, 1)))
    n = 6
    lam = Q(1, 128)

    def longest(z):
        for term in terms:
            if any(z[i] not in (-1, a) for i, a in term):
                continue
            block = [j for j, (i, _) in enumerate(term) if z[i] == -1]
            if not block:
                return ()
            choices = []
            for ans in product((0, 1), repeat=len(block)):
                y = list(z)
                for j, v in zip(block, ans):
                    y[term[j][0]] = v
                choices.append(((term, block, ans),) + longest(y))
            return max(choices, key=lambda path: sum(len(b) for _, b, _ in path))
        return ()

    def value(z):
        return any(all(z[i] == a for i, a in term) for term in terms)

    def influence(z):
        free = [i for i in range(n) if z[i] == -1]
        flips_total = 0
        for bits in product(range(2), repeat=len(free)):
            y = list(z)
            for i, v in zip(free, bits):
                y[i] = v
            initial = value(y)
            for i in free:
                y[i] ^= 1
                flips_total += value(y) != initial
                y[i] ^= 1
        return Q(flips_total, 2**len(free))

    def probability(z):
        f = z.count(-1)
        return lam**f * ((1-lam)/2)**(n-f)

    tails = [Q(0)]*(n+1)
    records = 0
    mean = Q(0)
    for z in product((-1, 0, 1), repeat=n):
        path = longest(z)
        depth = sum(len(block) for _, block, _ in path)
        mass = probability(z)
        sens = influence(z)
        mean += mass*sens
        check(sens <= depth, "tree influence")
        for t in range(1, depth+1):
            tails[t] += mass
            encoded = list(z)
            advice = []
            for term, block, answers in path:
                for j, bit in zip(block, answers):
                    i, a = term[j]
                    encoded[i] = a
                    advice.append((j, bit, j == block[-1]))
                if len(advice) >= t:
                    break
            check(mass == probability(encoded)*(2*lam/(1-lam))**len(advice),
                  "restriction likelihood")
            decoded = encoded[:]
            changed = []
            new_block = True
            for j, bit, last in advice:
                if new_block:
                    current = next((term for term in terms if all(decoded[i] == a
                                   for i, a in term)), None)
                    check(current is not None, "restriction decoding")
                i = current[j][0]
                decoded[i] = 1-bit if mut == "answer" else bit
                changed.append(i)
                new_block = last
            for i in changed:
                decoded[i] = -1
            check(tuple(decoded) == z, "restriction decoding")
            records += 1
    check(all(tails[t] <= Q(2, 4**t) for t in range(1, n+1)), "restriction tail")
    check(mean == (lam**2 if mut == "free" else lam)*influence((-1,)*n),
          "influence scaling")
    return f"restrictions={3**n}, decoded records={records}, mean influence={mean}"


def greedy(mut=""):
    vertices = range(6)
    edges = [frozenset(BASE[i:i+3]) for i in range(0, len(BASE), 3)]
    neighbors = [set().union(*(e for e in edges if i in e)) - {i} for i in vertices]
    totals = [0]*6
    for order in permutations(vertices):
        rank = [order.index(v) for v in vertices]
        accepted = set()
        for v in order:
            if not any(e <= accepted | {v} for e in edges):
                accepted.add(v)
        def has_path(v, length):
            return length == 0 or any(rank[j] < rank[v] and has_path(j, length-1)
                                      for j in neighbors[v])
        def decision(v):
            return not any(v in e and all(rank[j] < rank[v] for j in e-{v})
                           and all(decision(j) for j in e-{v}) for e in edges)
        for t in range(1, 7):
            found = {v for v in vertices if not has_path(v, t)
                     and (mut == "accept" or decision(v))}
            check(found <= accepted, "local subset")
            if t == 6:
                check(found == accepted, "local convergence")
            totals[t-1] += len(found)
    return f"greedy orders=720, sums retained at depths 1..6={totals}"


def rate_checks(mut=""):
    # d=2^(2^40) is referenced symbolically. From 1/2 < log 2 < 1,
    # E/(2r) < L < E/r. For 2<=r<=5, L/d < 2^(-100r).
    E = 2**40
    upper_rho = Q(1, 2**100)
    ms = []
    for r in (2, 3, 4, 5):
        k = r+1
        low_L = Q(E, 2*r)
        check(E-40 > 100*r, "symbolic density")
        eps = Q(1, 2)
        a, h = 1+eps, eps/4
        gain = h*((a-2*h)**r-1)
        m = 2 + int((a+1)/gain)
        if mut == "short":
            m = 2
        B = k*(m-1)
        ms.append(m)
        check((m-1)*gain > a+1, "tuple gain")
        check(2*B*(a*upper_rho)**k < Q(1, 2), "neighbor loss")
        # log(e/h)=1+3 log 2 <4. Here u_j<=2h rho n.
        entropy = (4*(a+2*h*(m-1)) + m*(m-1)*a) / low_L
        overlap = 2*m*B*a**(k+1)*upper_rho/k
        check(a-(m-1)*gain + entropy + overlap < -Q(1, 2), "tuple rate")
        check(a*upper_rho/2 < min(Q(1, 8), Q(1, 2*k)), "outside blocks")
        # d*rho >= L for rho<=1, r>=2.
        endpoint_rate = min(low_L*a*a/2048, low_L*(a/4)**k/(2*k))
        check(endpoint_rate > m*a+1, "endpoint rate")
        check(4*(h/8)+8*(h/16) <= h, "score gap")
        check(2*(4*h/128+h/8+h/8) <= h, "threshold gap")
    return f"symbolic d=2^(2^40), epsilon=1/2, r=2..5, tuple lengths={ms}"


def main():
    print("PC-14517 | finite exact checks | integers and fractions")
    tests = (configurations, cubes, coupling, partitions, endpoint, trace, lift,
             restrictions, greedy, rate_checks)
    for test in tests:
        print("PASS", test.__name__, test())
    # Each mutation must reach the intended mathematical check and be rejected.
    controls = (
        (configurations, "skip4", "cycle test"),
        (configurations, "orient", "cycle mean"),
        (cubes, "single", "joint validity"),
        (cubes, "walsh", "Walsh energy"),
        (coupling, "parallel", "coupled drop"),
        (coupling, "one", "coupled drop"),
        (partitions, "fresh", "fresh mass"),
        (endpoint, "lazy", "overlap decay"),
        (trace, "trace", "trace mass"),
        (lift, "reverse", "lift marginal"),
        (restrictions, "answer", "restriction decoding"),
        (restrictions, "free", "influence scaling"),
        (greedy, "accept", "local subset"),
        (rate_checks, "short", "tuple gain"),
    )
    for test, mutation, expected in controls:
        try:
            test(mutation)
        except Mismatch as error:
            check(str(error) == expected, "wrong rejection for " + mutation)
            print("REJECT", test.__name__ + "/" + mutation, "-", expected)
        else:
            raise Mismatch("mutation survived " + mutation)
    print("PASS", len(tests), "suites and", len(controls), "expected rejections")
    print("Scope: finite checks only. See proof.md for the asymptotic argument.")


if __name__ == "__main__":
    main()
