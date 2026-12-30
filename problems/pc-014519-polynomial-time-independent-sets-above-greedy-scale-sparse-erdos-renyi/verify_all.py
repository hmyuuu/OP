"""Finite exact checks for PC-14519. No input files or randomness."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, prod


class Failed(Exception):
    pass


def require(ok, tag):
    if not ok:
        raise Failed(tag)


def matchings(items):
    if not items:
        yield ()
        return
    for j in range(1, len(items)):
        for rest in matchings(items[1:j] + items[j+1:]):
            yield ((items[0], items[j]),) + rest


def orient(x, pairs, bits):
    y = list(x)
    for i, (u, v) in enumerate(pairs):
        if (bits >> i) & 1:
            y[u], y[v] = y[v], y[u]
    return tuple(y)


def edges(x):
    return tuple(tuple(sorted(x[i:i+2])) for i in range(0, len(x), 2))


def labels_to_rows(x):
    rows = defaultdict(list)
    for u, v in edges(x):
        rows[u].append(v)
        rows[v].append(u)
    return {u: tuple(sorted(v)) for u, v in rows.items()}


def simple(x):
    e = edges(x)
    return all(u != v for u, v in e) and len(set(e)) == len(e)


def constants(mut=""):
    # Affine inequalities after division by a>0. The worst endpoint is a=1/16.
    a = F(1, 16)
    delta = a/100
    require((2*delta+3)/16 <= 1, "core")
    require((1+delta)*(1+5*a)/(1-3*delta) <= 4, "type mass")
    require((1-2*delta)/(2*(1+delta)) >= F(1, 3), "stub fraction")
    # For d large take 4*m*u <= a/10. Three loss factors cost
    # at most a/10, 4*delta and delta, respectively.
    require(F(1, 10)+F(5, 100) < F(1, 4), "loss")
    # [(1-a/4)(1+3a) - (1+2a)]/a
    require(F(3, 4)-3*a/4 > 0 and 1+5*a < 2, "entropy")
    require(2*4-2 >= 6, "tuple length")
    require(2*(F(1, 8)+F(2, 32)) < 1, "rounding")
    require(1-F(2, 256) >= F(1, 2), "cross edges")
    require(F(1, 16)-F(4, 256) >= F(1, 32), "drift")
    require(F(1, 2*256) > F(1, 1024), "floor absorption")
    cutoff = 10**4 if mut == "mask" else 10**7
    require(F(1, 9*1024)-F(8, cutoff) >= F(1, 20000), "mask")
    # Disjoint-pair product and the rational bound used before exponentiating.
    for n in range(8, 130, 2):
        for k in range(1, n//8 + 1):
            z = [F(2*i, n-j) for i in range(k) for j in (0, 1)]
            require(max(z) <= F(1, 2) and 2*sum(z) <= F(4*k*k, n),
                    "disjoint cost")
            exact = F(factorial(n), factorial(n-2*k)*(n*(n-1))**k)
            require(prod(1-t for t in z) == exact, "disjoint product")
    return "scalar margins and disjoint-block costs"


def transcripts(mut=""):
    # Replay a nonconstant two-row rule on all labelled graphs on five vertices.
    n = 5
    pairs = list(combinations(range(n), 2))
    counts = Counter()
    links = {}
    for mask in range(1 << len(pairs)):
        adj = [0]*n
        for j, (u, v) in enumerate(pairs):
            if mask >> j & 1:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        deg = tuple(x.bit_count() for x in adj)
        first = deg.index(max(deg))
        second = (first+1+(adj[first] % (n-1))) % n
        chosen = (first, second)
        key = (deg, tuple((i, adj[i]) for i in chosen))
        counts[key] += 1
        rest = [v for v in range(n) if v not in chosen]
        rd = tuple(deg[v]-sum(adj[i] >> v & 1 for i in chosen) for v in rest)
        links[key] = rd
    for key, size in counts.items():
        rd = links[key]
        # Labelled completions after exposure.
        count = 0
        for w in product((0, 1), repeat=3):
            if (w[0]+w[1], w[0]+w[2], w[1]+w[2]) == rd:
                count += 1
        require(size == count, "transcript completions")
    # Separate larger residual degree sequences have multiple completions.
    tested = 0
    for seq in [(2, 2, 2, 2), (3, 2, 2, 2, 1), (2, 2, 2, 1, 1, 1, 1)]:
        stubs = tuple(i for i, d in enumerate(seq) for _ in range(d))
        law = Counter()
        for p in matchings(tuple(range(len(stubs)))):
            x = tuple(stubs[i] for edge in p for i in edge)
            if simple(x):
                law[tuple(sorted(edges(x)))] += 1
            tested += 1
        require(len(law) > 1 and set(law.values()) == {prod(map(factorial, seq))},
                "uniform simple pairing")
    return f"1024 graph transcripts and {tested} stub pairings"


def switches(mut=""):
    total = 0
    for n in range(4, 11, 2):
        for x in product((0, 1), repeat=n):
            r = sum(x)
            y = sum(x[i]*x[i+1] for i in range(0, n, 2))
            z = n//2-r+y
            cross = r-2*y
            outcomes = Counter()
            for i, j in combinations(range(n), 2):
                outcomes[0] += 1
                # Swapping two positions in one edge cannot change the count.
                diff = 0 if i//2 == j//2 else (x[j]-x[i])*(x[i ^ 1]-x[j ^ 1])
                outcomes[diff] += 1
                total += 2
            born = cross*(cross if mut == "birth" else cross-1)
            died = (2 if mut == "death" else 4)*y*z
            require(outcomes[1] == born, "birth")
            require(outcomes[-1] == died, "death")
            require(sum(outcomes.values()) == n*(n-1), "lazy count")
    return f"{total} elementary lazy switch outcomes"


def overlap(mut=""):
    # Three perfect matchings on six slots, including one repeated edge.
    ms = (((0, 1), (2, 3), (4, 5)), ((0, 1), (2, 4), (3, 5)),
          ((0, 2), (1, 4), (3, 5)))
    timeline = {}
    for t, mat in enumerate(ms):
        for e in mat:
            timeline[e] = timeline.get(e, 0) | (1 << t)
    # Integer weights of independent types. Bit j means membership at time j.
    weights = {0: 195, 1: 1, 2: 1, 4: 1, 3: 1, 7: 1}
    den = sum(weights.values())
    u = F(den-weights[0], den)
    probs = []
    for times in timeline.values():
        count = 0
        for i, wi in weights.items():
            for j, wj in weights.items():
                common = times & i & j
                count += wi*wj*(common.bit_count() if mut == "repeat" else bool(common))
        probs.append(F(count, den**2))
    fresh = 0
    for t in range(3):
        y = F(sum(w for i, w in weights.items() if i >> t & 1), den)
        x = F(sum(w for i, w in weights.items() if (i & ((2 << t)-1)) == 1 << t), den)
        fresh += 3*(2*x*y-x*x)
    require(sum(probs) >= fresh, "fresh lower bound")
    # Independent enumeration of the first failure and all edge marginals.
    fail = [0]*len(timeline)
    marg = [0]*len(timeline)
    for v in product(weights, repeat=6):
        mass = prod(weights[i] for i in v)
        first = True
        for j, ((s, t), times) in enumerate(timeline.items()):
            if v[s] & v[t] & times:
                marg[j] += mass
                if first:
                    first = False
                    fail[j] += mass
    remain = den**6
    for j, p in enumerate(probs):
        require(p == F(marg[j], den**6), "repeat")
        require(F(fail[j], remain) >= (1-12*u)*p, "avoidance")
        remain -= fail[j]
    require(remain > 0, "positive avoidance")
    # Check a fixed-count type law via labelled permutations and iid counts.
    sample = (0, 0, 0, 3, 4, 7)
    draws = Counter(sample)
    def avoid(v):
        return all(not (v[i] & v[j] & times)
                   for (i, j), times in timeline.items())
    accepted = sum(avoid(v) for v in permutations(sample))
    uniq = set(permutations(sample))
    require(F(accepted, factorial(6)) == F(sum(map(avoid, uniq)), len(uniq)),
            "conditioning")
    mass = F(len(uniq)*prod(draws[i] for i in sample), 6**6)
    require(mass >= F(1, 7**len(draws)), "mode cost")
    return f"{len(weights)**6} weighted type assignments, {len(timeline)} distinct edges"


def truncation(mut=""):
    n = 7
    checked = 0
    for size in range(1, n+1):
        table = {}
        for x in range(1 << n):
            if x.bit_count() >= size:
                bits = [1 << i for i in range(n) if x >> i & 1]
                if mut == "prefix" and x & 1:
                    bits.reverse()
                table[x] = sum(bits[:size])
        for x, sx in table.items():
            for y, sy in table.items():
                mx = max((x & ~y).bit_count(), (y & ~x).bit_count())
                require((sx ^ sy).bit_count() <= 2*mx, "prefix")
                checked += 1
    return f"{checked} pairs of truncated sets"


def kernel(mut=""):
    # Exact projected transition on the marked slots of a uniformly placed 3-set.
    n, k = 6, 2
    states = [x for x in product((0, 1), repeat=n) if sum(x) == 3]
    pairs = tuple(combinations(range(n), 2))
    masks = [(e, f) for e, f in combinations(pairs, k) if not set(e) & set(f)]
    rows = defaultdict(Counter)
    for p in masks:
        cells = defaultdict(Counter)
        active = {v for e in p for v in e}
        for x in states:
            cell = (tuple(x[v] for v in range(n) if v not in active),
                    tuple(x[u]+x[v] for u, v in p))
            for bits in range(1 << k):
                y = orient(x, p, bits)
                value = 2 if mut == "resample" and bits == 0 else 1
                rows[x][y] += value
                cells[cell][x, y] += value
        for law in cells.values():
            support = {x for x, y in law}
            require(len(law) == len(support)**2 and len(set(law.values())) == 1,
                    "resample")
    den = len(masks)*(1 << k)
    ok = lambda x: x[0] or (x[1] and not x[3])
    good = defaultdict(Counter)
    for x in states:
        require(sum(rows[x].values()) == den, "mass")
        for y, v in rows[x].items():
            require(rows[y][x] == v, "reversible")
            if ok(x) and ok(y) and sum(a != b for a, b in zip(x, y)) <= 2:
                good[x][y] = v
    vec = {x: 1 for x in states}
    for t in range(1, 11):
        vec = {x: sum(v*vec[y] for y, v in good[x].items()) for x in states}
        mass = F(sum(vec.values()), len(states)*den**t)
        if t == 1:
            single = mass
        if t % 2 == 0:
            require(mass >= single**t, "even path")
    return f"{len(masks)} masks, {len(states)} states, good-pair probability {single}"


def subcubes(mut=""):
    initial = (0, 1, 1, 2, 2, 3, 3, 0)
    n = len(initial)
    m = n//2
    legal = free = 0
    for p in matchings(tuple(range(n))):
        bit_at = {slot: j for j, e in enumerate(p) for slot in e}
        cube = [orient(initial, p, b) for b in range(1 << m)]
        unsafe = 0
        for x in cube:
            ed = edges(x)
            for j, e in enumerate(ed):
                if e[0] == e[1] or (mut != "parallel" and ed.count(e) > 1):
                    unsafe |= (1 << bit_at[2*j]) | (1 << bit_at[2*j+1])
        rows = list(map(labels_to_rows, cube))
        status = {}
        for bits, x in enumerate(cube):
            key = bits & unsafe
            require(status.setdefault(key, simple(x)) == simple(x), "parallel")
            if simple(x):
                legal += 1
                free += m-unsafe.bit_count()
        # Scope of each row on the full cube and support of each switch.
        for v in range(4):
            scope = set()
            for i, label in enumerate(initial):
                if label == v:
                    j = bit_at[i]
                    scope.add(j)
                    scope.update(bit_at[l ^ 1] for l in p[j])
            require(len(scope) <= 3*initial.count(v), "degree")
            code = sum(1 << i for i in scope)
            seen = {}
            for b, rx in enumerate(rows):
                require(seen.setdefault(b & code, rx[v]) == rx[v], "scope")
        for b, x in enumerate(cube):
            for active in range(1 << m):
                touched = set()
                for j, edge in enumerate(p):
                    if active >> j & 1:
                        for i in edge:
                            touched.add(x[i])
                            if mut != "partners":
                                touched.add(x[i ^ 1])
                changed = {v for v in range(4) if rows[b][v] != rows[b ^ active][v]}
                require(changed <= touched, "partners")
    require(free > 0, "nontrivial cubes")
    return f"105 full matchings, {legal} simple orientations, {free} safe bit incidences"


def fractional():
    # A promise on the 15 labelled matchings of six vertices, with actual
    # independent sets selected by an arbitrary joint rule. Distinct perfect
    # matchings differ on at least four rows. Weight 1/4 per row certifies a bit.
    graphs = list(matchings(tuple(range(6))))
    xlist = [tuple(i for e in p for i in e) for p in graphs]
    rows = list(map(labels_to_rows, xlist))
    answers = [set(e[j % 2] for e in p) for j, p in enumerate(graphs)]
    checks = 0
    for i, x in enumerate(xlist):
        for j, y in enumerate(xlist):
            changed = {v for v in range(6) if rows[i][v] != rows[j][v]}
            for v in answers[i]-answers[j]:
                require(F(len(changed), 4) >= 1, "fractional promise")
        for k in (1, 2, 3):
            total = count = 0
            for p in matchings(tuple(range(6))):
                for active in combinations(p, k):
                    z = {x[s] for pair in active for a in pair for s in (a, a ^ 1)}
                    total += len(z)
                    count += 1
                    for b in range(1 << k):
                        moved = orient(x, active, b)
                        j = graphs.index(tuple(sorted(edges(moved))))
                        lost = len(answers[i]-answers[j])
                        require(lost*4 <= len(answers[i])*len(z), "fractional transfer")
                        checks += 1
            require(F(total, count) <= 4*k, "touch average")
    return f"{checks} fractional-certificate transfers"


def sign(x):
    return 1 if x >= 0 else -1


def parity(x):
    return -1 if x.bit_count() % 2 else 1


def fourier(mut=""):
    # Complete ternary coefficient family of multilinear quadratic scores.
    m = 3
    size = 1 << m
    basis = [[parity(s & x) for x in range(size)] for s in range(size)]
    count = 0
    for co in product((-1, 0, 1), repeat=size-1):
        f = [sum(c*basis[s][x] for s, c in enumerate(co)) for x in range(size)]
        h = [sign(z) for z in f]
        spec = [sum(h[x]*row[x] for x in range(size)) for row in basis]
        require(sum(t*t for t in spec) == size**2, "Parseval")
        influences = sum(h[x] != h[x ^ (1 << i)] for x in range(size) for i in range(m))
        weighted = sum(((s.bit_count() if mut != "influence" else int(s != 0))*v*v)
                       for s, v in enumerate(spec))
        require(weighted == influences*size, "influence")
        expr = sq = offdiag = 0
        for x in range(size):
            deriv_signs = []
            for i in range(m):
                bit = 1 << i
                deriv_signs.append(sign(f[x & ~bit]-f[x | bit]))
            z = sum(basis[1 << i][x]*v for i, v in enumerate(deriv_signs))
            expr += h[x]*z
            sq += z*z
            for i, s in enumerate(deriv_signs):
                for j in range(m):
                    if i != j:
                        y = x ^ (1 << j)
                        offdiag += s != sign(f[y & ~(1 << i)]-f[y | (1 << i)])
        require(expr == influences and expr**2 <= size*sq, "sign derivative")
        require(sq <= m*size+offdiag, "sensitivity recursion")
        # An exact check of centering by conditional expectation on all masks.
        for active in range(1, size):
            sums = Counter()
            for x in range(size):
                sums[x & ~active] += h[x]
            mult = 1 << active.bit_count()
            diff = sum((mult*h[x]-sums[x & ~active])**2 for x in range(size))
            removed = sum(v*v for s, v in enumerate(spec) if s & active)
            require(diff*size == removed*mult**2, "conditional variance")
        count += 1
    return f"{count} quadratic score tables, exact influences and center losses"


def grid(mut=""):
    # True squared score differences averaged over refreshed subsets by
    # monomial survival. Compare with direct enumeration on a smaller cube.
    terms = {(): 2, (0,): 1, (1,): -2, (2, 4): 4, (1, 3): -1, (2, 3): 2}
    initial = sum(terms.values())
    centered = dict(terms)
    centered[()] -= initial
    coeff = Counter()
    for s, c in centered.items():
        for t, v in centered.items():
            key = len(set(s) ^ set(t))
            coeff[key] += c*v
    def q(m, j):
        return sum(c*F(comb(m-j, t), comb(m, t)) for t, c in coeff.items())
    for k in range(6):
        tot = nr = 0
        for selected in combinations(range(5), k):
            for signs in product((1, -1), repeat=k):
                x = dict(zip(selected, signs))
                fx = sum(c*prod(x.get(i, 1) for i in s) for s, c in terms.items())
                tot += (fx-initial)**2
                nr += 1
        require(q(5, k) == F(tot, nr), "grid expectation")
    m, degree = 128, 4
    vals = [q(m, k) for k in range(m+1)]
    if mut == "grid":
        vals[37] += 1
    require(vals[0] == 0 and degree**2 <= m//4, "grid boundary")
    bound = sum(abs(v) for v in terms.values())**2
    require(all(0 <= v <= 4*bound and v*m <= 32*degree**2*bound*k
                for k, v in enumerate(vals)), "grid bound")
    for j in range(degree+1):
        vals = [y-x for x, y in zip(vals, vals[1:])]
    require(not any(vals), "grid")
    return "exact refresh polynomial, 129 grid values and fifth differences"


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def minor(a, i, j):
    return tuple(tuple(x for l, x in enumerate(row) if l != j)
                 for u, row in enumerate(a) if u != i)


def det(a):
    if not a:
        return 1
    return sum((-1)**j * t * det(minor(a, 0, j)) for j, t in enumerate(a[0]))


def classifier(mut=""):
    # The four square corners, one center and one edge midpoint, with intercept.
    points = ((1, -1, -1), (1, 1, -1), (1, 1, 1), (1, -1, 1),
              (1, 0, 0), (1, 0, -1))
    m = len(points)
    all_ids = tuple(range(m))
    patterns = {tuple(sign(dot(v, w)) for v in points)
                for w in product(range(-4, 5), repeat=3)}
    rules = []
    singular = 0
    for size in range(1, 4):
        for ids in combinations(all_ids, size):
            z = [points[i] for i in ids]
            gram = tuple(tuple(dot(u, v) for v in z) for u in z)
            val = det(gram)
            require(val >= 0, "Gram determinant")
            if not val:
                singular += 1
                continue
            adj = tuple(tuple((-1)**(i+j)*det(minor(gram, j, i))
                              for j in range(size)) for i in range(size))
            for y in product((-1, 1), repeat=size):
                coeff = y if mut == "adjugate" else tuple(dot(row, y) for row in adj)
                numerator = tuple(dot(column, coeff) for column in zip(*z))
                pred = tuple(dot(v, numerator) for v in points)
                require(all(pred[i] == val*b for i, b in zip(ids, y)), "adjugate")
                rules.append((ids, y, tuple(F(v, val) for v in pred)))
    require(singular > 0, "dependent support")
    # For every sample support, all observed patterns admit a signed subset
    # encoding with all sample margins >=1. Strictly feasible sign patterns
    # are counted without relying on floating-point optimization.
    checks = 0
    for s in range(1, m+1):
        for sample in combinations(all_ids, s):
            reconstructible = set()
            for ids, y, pred in rules:
                if set(ids) <= set(sample) and all(abs(pred[i]) >= 1 for i in sample):
                    reconstructible.add(tuple(sign(pred[i]) for i in sample))
            projected = {tuple(y[i] for i in sample) for y in patterns}
            require(projected <= reconstructible, "sample compression")
            require(len(reconstructible) <= (2*s+1)**3, "list")
            checks += len(projected)
    # Conditional miss probability for a disagreeing set of cardinality h
    # under sampling with replacement, enumerating all length-four samples.
    for h in range(m+1):
        missed = sum(all(i >= h for i in draw)
                     for draw in product(all_ids, repeat=4))
        require(F(missed, m**4) == (1-F(h, m))**4, "sample miss")
    return f"{len(rules)} signed bases, {checks} sample patterns, {singular} singular subsets"


def main():
    print("PC-14519 | finite checks | integers and rational arithmetic")
    suite = [constants, transcripts, switches, overlap, truncation, kernel,
             subcubes, fractional, fourier, grid, classifier]
    for i, check in enumerate(suite, 1):
        description = check()
        print(f"PASS {i:02d}  {description}")
    # The same checks run against altered mathematics. Only the intended
    # rejection counts. An unrelated error or a surviving mutant stops the run.
    mutants = [
        (constants, "mask", "increase the allowed block size"),
        (switches, "birth", "allow both crossing slots on one edge"),
        (switches, "death", "halve the number of decreasing switches"),
        (overlap, "repeat", "sum repeated edge events with multiplicity"),
        (truncation, "prefix", "let the prefix order depend on the input"),
        (kernel, "resample", "double the no-swap weight"),
        (subcubes, "parallel", "mark loops only"),
        (subcubes, "partners", "omit fixed edge partners from affected rows"),
        (fourier, "influence", "give every nonconstant frequency weight one"),
        (grid, "grid", "corrupt one interior refresh expectation"),
        (classifier, "adjugate", "replace Gram adjugate by the identity"),
    ]
    for i, (test, mutation, description) in enumerate(mutants, 1):
        try:
            test(mutation)
        except Failed as exc:
            if str(exc) != mutation:
                raise
            print(f"REJECT {i:02d}  {description}")
        else:
            raise Failed("surviving mutation " + mutation)
    print(f"PASS {len(suite)} positive groups and {len(mutants)} rejected mutations")
    print("Scope: finite checks only. The asymptotic argument is in proof.md.")


if __name__ == "__main__":
    main()
