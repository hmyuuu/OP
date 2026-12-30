"""Finite exact diagnostics for PC-14518. No inputs, downloads or floating point."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial


def require(condition, reason):
    if not condition:
        raise AssertionError(reason)


def weight(x):
    return bin(x).count("1")


def ceilq(x):
    return -(-x.numerator // x.denominator)


def cycles():
    # Four vertices of degree 2, four blocks of size 2.
    # Also three vertices of degree 2, two blocks of size 3.
    count = 0
    for n, k in ((4, 2), (3, 3)):
        d = 2
        N = n*d
        m = N//k
        doubles = squares = 0
        for perm in permutations(range(N)):
            a = [[0]*n for _ in range(m)]
            for i, stub in enumerate(perm):
                a[i//k][stub//d] += 1
            doubles += sum(x*(x-1)//2 for row in a for x in row)
            for x, y in combinations(a, 2):
                squares += sum(x[i]*x[j]*y[i]*y[j] for i, j in combinations(range(n), 2))
            count += 1
        for j, actual in enumerate((doubles, squares), start=1):
            want = comb(n, j)*comb(m, j)*factorial(j)**2*(d*(d-1)*k*(k-1))**j
            require(actual*2*j == want*factorial(N-2*j), "incidence cycle mean")
    return count


def constants(mutation=""):
    cases = 0
    for k in range(2, 13):
        for eps in (Q(1, 100), Q(1, 16), Q(1, 4), Q(1, 2), Q(7, 8)):
            b, a = 1 + eps/2, eps/8
            u = (b-a)**(k-1) - 1
            h = 2+ceilq((b+1)/(a*u))
            if mutation == "short":
                h = 2
            require(b-(h-1)*a*u <= -1, "insufficient entropy deficit")
            require(6*a/8 < a and b+a/8 < 1+eps and b-a > 1,
                    "trimming or escape slack")
            for i in range(17):
                x = a*(1+Q(i, 16))
                t = b-x/2
                # Average over the symmetric interval, expanded by even powers.
                avg = sum(comb(k-1, j)*t**(k-1-j)*(x/2)**j/(j+1)
                          for j in range(0, k, 2))
                require(k*x*avg == b**k-(b-x)**k, "secant formula")
                require(x*(avg-1) >= a*u, "fresh-set inequality")
                cases += 1
    # Verify the layer telescope and n-dependent slack at a finite grid.
    for steps in (1, 2, 5, 11, 127):
        widths = sum(Q(1, 4*(i+1)*(i+2)) for i in range(steps))
        require(widths == Q(steps, 4*(steps+1)), "layer widths")
    return cases


def partitions6():
    for pair in combinations(range(1, 6), 2):
        b = (0,)+pair
        yield (b, tuple(i for i in range(6) if i not in b))


def law(mutation=""):
    # Exact conditional law for three types, two distinct stubs per type.
    hist = Counter(tuple(x//2 for x in p) for p in permutations(range(6)))
    words = list(product(range(3), repeat=6))
    cond = Counter(w for w in words if all(w.count(i) == 2 for i in range(3)))
    if mutation == "iid":
        cond = Counter(words)
    require(hist == Counter({w: 8*c for w, c in cond.items()}),
            "fixed-count slot law")
    require(len(cond)*7**3 >= 3**6, "type mass")
    return len(hist)


def flags(mutation=""):
    # Membership types: neither, first only, second only, both.
    # Probabilities (253,1,1,1)/256 keep the lower bound positive.
    total = 256**6
    pmax = Q(1, 128)**3
    joint = Q(1, 64)**4
    J = 3
    require(2*J*pmax <= Q(1, 2), "small flag probability")
    first = next(partitions6())
    tested = 0
    for second in partitions6():
        blocks = first+second
        freq = [0]*16
        for w in product(range(4), repeat=6):
            mask = 0
            for i, block in enumerate(blocks):
                bit = 1 << (i//2)
                if not all(w[j] & bit for j in block):
                    continue
                if i >= 2 and mutation != "stale" and all(w[j] & 1 for j in block):
                    continue
                mask |= 1 << i
            freq[mask] += 253**w.count(0)
        require(sum(freq) == total, "flag law normalization")
        for i, block in enumerate(blocks):
            for j in range(i):
                pair = sum(f for m, f in enumerate(freq) if m>>i & 1 and m>>j & 1)
                if blocks[j] == block:
                    require(pair == 0, "coincident flags are not exclusive")
                elif set(blocks[j]).intersection(block):
                    require(pair <= joint*total, "intersecting flags")
            p = pmax if i < 2 else pmax-Q(1, 256)**3
            require(p > 2*J*joint, "vacuous lower bound")
            for excluded in range(16):
                if excluded >> i & 1:
                    continue
                den = sum(f for m, f in enumerate(freq) if not m & excluded)
                num = sum(f for m, f in enumerate(freq)
                          if not m & excluded and m>>i & 1)
                require(den > 0, "avoidance positivity")
                prob = Q(num, den)
                require(excluded or prob == p, "first marginal")
                require(p-2*J*joint <= prob <= 2*pmax, "avoidance bounds")
                tested += 1
    return tested


def swap(w, i, j):
    v = list(w)
    v[i], v[j] = v[j], v[i]
    return tuple(v)


def coupled(mutation=""):
    # By relabelling stubs the first bijection can be fixed to identity.
    checked = 0
    for size in range(2, 7):
        x = tuple(range(size))
        for y in permutations(x):
            dist = sum(i != j for i, j in zip(x, y))
            drops = 0
            second_moves = set()
            for i, stub in product(x, repeat=2):
                j = stub if mutation == "position" else y.index(stub)
                u, v = swap(x, i, stub), swap(y, i, j)
                second_moves.add((i, j))
                after = sum(a != b for a, b in zip(u, v))
                require(after <= dist, "disagreement increased")
                drops += after < dist
                checked += 1
            require(len(second_moves) == size**2, "wrong second marginal")
            require(drops >= dist**2, "missing coupling drift")
    return checked


def allowed(blocks, linear):
    edges = [frozenset(b) for b in blocks]
    return (all(len(e) == 3 for e in edges) and len(set(edges)) == len(edges)
            and (not linear or all(len(a & b) <= 1 for a, b in combinations(edges, 2))))


def orient(blocks, picks, mask):
    out = [list(b) for b in blocks]
    for i in range(len(blocks)//2):
        if mask >> i & 1:
            a, b = 2*i, 2*i+1
            u, v = picks[a], picks[b]
            out[a][u], out[b][v] = out[b][v], out[a][u]
    return tuple(tuple(b) for b in out)


def coloring(blocks):
    supports = [set(blocks[i]+blocks[i+1]) for i in range(0, len(blocks), 2)]
    result = []
    for i, s in enumerate(supports):
        used = {result[j] for j in range(i) if s & supports[j]}
        result.append(next(j for j in range(len(blocks)) if j not in used))
    return tuple(result)


def cubes(mutation=""):
    # Two copies of the linear 2-regular triple system dual to K4.
    core = ((0, 1, 2), (0, 3, 4), (1, 3, 5), (2, 4, 5))
    extra = tuple(tuple(x+6 for x in b) for b in core)
    layouts = [core+extra, tuple(b for pair in zip(core, extra) for b in pair)]
    counts = Counter()
    for blocks in layouts:
        colors = coloring(blocks)
        if mutation == "merge":
            colors = (0,)*4
        for p in product(range(3), repeat=4):
            picks = p+p
            orbit = {i: orient(blocks, picks, i) for i in range(16)}
            require(all(coloring(v) == coloring(blocks) for v in orbit.values()),
                    "orientation-dependent coloring")
            for linear in (True, False):
                good = {i: set(map(frozenset, v)) for i, v in orbit.items()
                        if allowed(v, linear)}
                for col in sorted(set(colors)):
                    bits = [1 << j for j in range(4) if colors[j] == col]
                    groups = defaultdict(set)
                    for w in good:
                        groups[w & ~sum(bits)].add(w)
                    for group in groups.values():
                        z = min(group)
                        free = [bit for bit in bits if any((w ^ z) & bit for w in group)]
                        require(len(group) == 2**len(free), "orientation set is not a cube")
                        counts[len(free)] += 1
                        # Affine incidence identity for all possible edge labels.
                        labels = set.union(*(good[w] for w in group))
                        for w in group:
                            active = [bit for bit in free if (w ^ z) & bit]
                            if len(active) < 2:
                                continue
                            for e in labels:
                                base = int(e in good[z])
                                predicted = base+sum(int(e in good[z ^ t])-base for t in active)
                                require(predicted == (e in good[w]), "nonaffine incidence")
    require(counts[0] and counts[1] and counts[2], "missing cube dimensions")
    return sorted(counts.items())


def fourier(mutation=""):
    # All Boolean truth tables on 3 signs. Walsh coefficients scaled by 8.
    for table in range(256):
        f = [(table >> j) & 1 for j in range(8)]
        hat = [sum(v*(-1)**weight(i & mask) for i, v in enumerate(f))
               for mask in range(8)]
        degree = max((weight(i) for i, v in enumerate(hat) if v), default=0)
        changes = [sum((f[x]-f[x ^ bit])**2 for bit in (1, 2, 4)) for x in range(8)]
        factor = 2 if mutation == "half" else 4
        require(8*sum(changes) == factor*sum(weight(i)*v*v for i, v in enumerate(hat)),
                "Walsh flip normalization")
        require(sum(changes) <= 4*degree*sum(f), "mean squared variation")
        require(max(changes) <= degree**2, "endpoint derivative bound")
    # T_{j+1}'(1) = 2 + 2 T_j'(1) - T_{j-1}'(1).
    a, b = 0, 1
    for j in range(1, 101):
        require(b == j*j, "Chebyshev derivative")
        a, b = b, 2+2*b-a
    return 256



def bits(vertices):
    return sum(1 << x for x in vertices)


def independent(s, edges):
    return all(s & e != e for e in edges)


def systems(linear):
    for h in combinations(combinations(range(6), 3), 4):
        if all(sum(i in block for block in h) == 2 for i in range(6)):
            if allowed(h, linear):
                yield h


def trimmed(s, length, reverse=False):
    order = reversed(range(6)) if reverse else range(6)
    return bits([i for i in order if (1 << i) & s][:length])


def trimming(mutation=""):
    count = 0
    for s, t in product(range(64), repeat=2):
        for length in range(1, min(weight(s), weight(t))+1):
            a = trimmed(s, length)
            b = trimmed(t, length, mutation == "reverse")
            require(weight(a ^ b) <= 2*weight(s ^ t), "inconsistent trimming order")
            count += 1
    return count


def regular_walk(mutation=""):
    # Complete simple and linear 2-regular 3-uniform ensembles on six vertices.
    # Hold invalid proposals in P. Remove them in the survival kernel K.
    results = []
    for linear in (False, True):
        graphs = list(systems(linear))
        index = {g: i for i, g in enumerate(graphs)}
        den = 12**2
        size = len(graphs)
        z = [15 if (0, 1, 2) not in h else 60 for h in graphs]
        cost = []
        for h, mark in zip(graphs, z):
            edges = tuple(map(bits, h))
            cost.append(min(max(4-weight(s), 0)+weight(s ^ mark)
                            for s in range(64) if independent(s, edges)))
        A = {i for i in range(size) if cost[i] == 0}
        require(0 < len(A) < size, "trivial test set")
        P, K = [Counter() for _ in graphs], [Counter() for _ in graphs]
        failures = 0
        for i, h in enumerate(graphs):
            w = sum(h, ())
            for a, b in product(range(12), repeat=2):
                v = swap(w, a, b)
                blocks = tuple(tuple(sorted(v[j:j+3])) for j in range(0, 12, 3))
                valid = allowed(blocks, linear)
                j = index[tuple(sorted(blocks))] if valid else i
                failures += not valid
                P[i][j] += 1
                change = weight(z[i] ^ z[j])
                require(abs(cost[i]-cost[j]) <= change+4, "repair Lipschitz bound")
                if valid and i in A and j in A and change <= 1:
                    K[i][j] += 1
            require(sum(P[i].values()) == den, "switch normalization")
        if mutation == "oriented":
            i, j = next((i, j) for i in A for j in K[i] if i != j)
            K[i][j] -= 1
        for i in range(size):
            require(all(P[j][i] == v for j, v in P[i].items()), "switch reversibility")
            require(all(K[j][i] == v for j, v in K[i].items()), "killed reversibility")
            require(all(v <= P[i][j] for j, v in K[i].items()), "lost kernel domination")
        # Integer path counts, with the common factor 144^t left out.
        paths = [int(i in A) for i in range(size)]
        retained = sum(sum(row.values()) for row in K)
        require(0 < retained < den*len(A), "trivial survival fraction")
        for t in range(1, 13):
            paths = [sum(num*paths[j] for j, num in row.items()) for row in K]
            if t % 2 == 0:
                require(sum(paths)*len(A)**(t-1) >= retained**t, "even-power Jensen")
        results.append((size, failures, len(A), str(Q(retained, den*len(A)))))
    return results


def probes():
    # Query two entire lists, choosing the second vertex from the first reply.
    base = next(systems(True))
    h = tuple(tuple(u+shift for u in b) for shift in (0, 6, 12) for b in base)
    n, k = 18, 3
    w = sum(h, ())

    def trace(blocks, i):
        first = tuple(b for b in blocks if i in b)
        j = (max(first[0])+7) % n
        return first, tuple(b for b in blocks if j in b), j

    traces = [trace(h, i) for i in range(n)]
    changes = [0]*n
    for a, b in product(range(len(w)), repeat=2):
        v = swap(w, a, b)
        blocks = tuple(tuple(sorted(v[j:j+3])) for j in range(0, len(w), 3))
        if not allowed(blocks, False):
            continue
        touched = set(h[a//k]+h[b//k])
        new = sorted(blocks)
        for i, old in enumerate(traces):
            if trace(new, i) != old:
                changes[i] += 1
                require(i in touched or old[-1] in touched, "first query divergence")
    require(0 < n*max(changes) <= 2*k*2*len(w)**2, "adaptive probe rate")
    return str(Q(max(changes), len(w)**2))


def greedy():
    # Every vertex order on one labelled example, all cutoff radii 1 through 6.
    h = next(systems(True))
    edges = tuple(map(bits, h))
    nbr = [{w for e in h if i in e for w in e if w != i} for i in range(6)]
    checked = 0
    for order in permutations(range(6)):
        full = 0
        depth = {}
        for i in order:
            earlier = [depth[j] for j in nbr[i] if j in depth]
            depth[i] = max(earlier, default=-1)+1
            if independent(full | (1 << i), edges):
                full |= 1 << i

        def recurse(i, remaining):
            if not remaining:
                return None
            known = 0
            for j in nbr[i]:
                if order.index(j) < order.index(i):
                    result = recurse(j, remaining-1)
                    if result is None:
                        return None
                    if result:
                        known |= 1 << j
            return independent(known | (1 << i), edges)

        for radius in range(1, 7):
            actual = bits(i for i in range(6) if recurse(i, radius))
            target = full & bits(i for i in range(6) if depth[i] < radius)
            require(actual == target and independent(actual, edges), "priority recursion")
            checked += 1
    require(checked == 6*factorial(6), "priority order count")
    return checked


def main():
    print("PC-14518 | Partial Result | exact finite diagnostics")
    print("Configurations for incidence cycle means:", cycles())
    print("Secant and deficit cases:", constants())
    print("Fixed-count type words:", law())
    print("Conditional flag comparisons:", flags())
    print("Coupled updates:", coupled())
    print("Orientation cubes (dimension, count):", cubes())
    print("Boolean truth tables:", fourier())
    print("Trimmed ordered pairs with size choice:", trimming())
    print("Walk (graphs, invalid proposals, good states, retention):")
    for label, result in zip(("simple", "linear"), regular_walk()):
        print(" ", label, result)
    print("Maximum two-query trace change probability:", probes())
    print("Priority order and radius cases:", greedy())
    controls = [
        (constants, "short", "insufficient entropy deficit"),
        (law, "iid", "fixed-count slot law"),
        (flags, "stale", "coincident flags are not exclusive"),
        (coupled, "position", "missing coupling drift"),
        (cubes, "merge", "orientation set is not a cube"),
        (fourier, "half", "Walsh flip normalization"),
        (trimming, "reverse", "inconsistent trimming order"),
        (regular_walk, "oriented", "killed reversibility"),
    ]
    for fn, mutation, expected in controls:
        try:
            fn(mutation)
        except AssertionError as exc:
            if str(exc) != expected:
                raise
            print("Rejected", mutation, "-", expected)
        else:
            raise AssertionError("undetected mutation "+mutation)
    print("PASS | all checks passed and", len(controls), "mutations rejected")
    print("Finite diagnostics only. The asymptotic proof requires expert review.")


if __name__ == "__main__":
    main()
