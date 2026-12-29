#!/usr/bin/env python3
"""Exact finite checks for PC-11598. No file inputs, network, threads or randomness."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import factorial


class CheckFailure(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise CheckFailure(reason)


def equal(actual, expected, reason):
    require(actual == expected, reason)


rejected = []


def negative(name, test, *args):
    """Use the positive checker on a deliberately false input. Fail closed."""
    try:
        test(*args)
    except CheckFailure as error:
        equal(str(error), name, "unexpected reason for rejection")
        rejected.append(name)
    else:
        raise CheckFailure("undetected mutation " + name)


def compose(x, y):
    return tuple(x[j] for j in y)


def inverse(x):
    return tuple(x.index(j) for j in range(len(x)))


def switch(a):
    n = len(a)
    return tuple(n + j for j in inverse(a)) + a


def partitions(n, cap):
    if not n:
        yield ()
    for k in range(min(cap, n), 0, -1):
        for tail in partitions(n-k, k):
            yield (k,) + tail


@lru_cache(None)
def tableaux(shape):
    if not shape:
        return 1
    total = 0
    for i, width in enumerate(shape):
        if i+1 == len(shape) or width > shape[i+1]:
            new = (width-1,) if width > 1 else ()
            total += tableaux(shape[:i] + new + shape[i+1:])
    return total


def check_walk():
    # Direct multiplication in S_(2n), independent of the character calculation.
    for n in range(2, 5):
        m = factorial(n)
        identity = tuple(range(2*n))
        hs = [switch(a) for a in permutations(range(n))]
        equal(len(set(hs)), m, "swap count")
        require(all(compose(h, h) == identity and all(i != j for i, j in enumerate(h))
                    for h in hs), "fixed point free involutions")
        degrees = [tableaux(x) for x in partitions(n, n)]
        equal(sum(d*d for d in degrees), m, "regular dimensions")
        zeta = sum(Q(1, d*d) for d in degrees)
        counts = {identity: 1}
        for step in range(1, 7):
            nxt = Counter()
            for x, count in counts.items():
                for h in hs:
                    nxt[compose(x, h)] += count
            counts = nxt
            equal(sum(counts.values()), m**step, "walk mass")
            if step % 2 == 0:
                equal(counts[identity], max(counts.values()), "return maximum")
                value = Q(counts[identity] * m*m, m**step)
                target = {2: m, 4: len(degrees), 6: zeta}[step]
                equal(value, target, "return moment")
                if n == 4 and step == 4:
                    negative("return moment", equal, value, target-1, "return moment")
        print(f"Walk n={n}  swaps={m}  scaled returns at 4,6 steps={len(degrees)},{zeta}")
    negative("swap count", equal, len(set(hs[:-1])), m, "swap count")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def transpose(A):
    return list(zip(*A))


def matrix_product(A, B):
    cols = transpose(B)
    return [[dot(r, c) for c in cols] for r in A]


def inner(A, B):
    return sum(dot(r, s) for r, s in zip(A, B))


def trace(A):
    return sum(r[i] for i, r in enumerate(A))


def quadratic_norm(M):
    # Sum of both singular values, squared, for a real two by two matrix.
    return inner(M, M) + 2*abs(M[0][0]*M[1][1] - M[1][0]*M[0][1])


def check_rank():
    # The tetrahedron realization of the three-dimensional irrep of S4.
    verts = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    actions = []
    for perm in permutations(range(4)):
        raw = matrix_product(transpose([verts[x] for x in perm]), verts)
        require(all(x % 4 == 0 for row in raw for x in row), "tetrahedron entries")
        R = [[x//4 for x in row] for row in raw]
        equal(matrix_product(R, transpose(R)), [[1,0,0],[0,1,0],[0,0,1]], "orthogonal")
        actions.append(R)
    equal(sum(trace(R)**2 for R in actions), 24, "irreducible character")
    pairs = list(product(range(3), repeat=2))
    swaps = [[[R[i][l]*R[k][j] for k, l in pairs] for i, j in pairs] for R in actions]
    require(all(inner(U, transpose(U)) == 9 for U in swaps), "swap self-adjoint")
    cases = 0
    for stride in (1, 2, 4, 5, 7, 8):
        for offset in range(9):
            order = [(stride*i+offset) % 9 for i in range(9)]
            a, b = [0]*9, [0]*9
            for j, z in enumerate((1, 2, -2, 0, 0, 0, 0, 0, 0)):
                a[order[j]] = z
            b[order[3]], b[order[4]] = 6, -8
            A = [a, b]
            # C = 30 * sqrt(A^T A) has integral entries.
            C = [[10*a[i]*a[j]+3*b[i]*b[j] for j in range(9)] for i in range(9)]
            gram = matrix_product(transpose(A), A)
            equal(matrix_product(C, C), [[900*z for z in r] for r in gram], "positive root")
            t = inner(C, C)
            equal(t, 900*inner(A, A), "rank normalization")
            X = C
            moments = []
            norm_sum = 0
            for power in range(1, 7):
                acc = [[0]*9 for _ in range(9)]
                for U in swaps:
                    # U is a symmetric signed permutation.
                    idx = [(j, x) for row in U for j, x in enumerate(row) if x]
                    equal(len(idx), 9, "signed permutation")
                    for i, (k, s) in enumerate(idx):
                        for j, (l, v) in enumerate(idx):
                            acc[i][j] += s*v*X[k][l]
                    if power == 1:
                        M = matrix_product(matrix_product(A, U), transpose(A))
                        norm_sq = quadratic_norm(M)
                        corr = inner(C, matrix_product(matrix_product(U, C), U))
                        require(900**2*norm_sq <= t*corr, "trace norm inequality")
                        norm_sum += norm_sq
                X = acc
                moments.append(Q(inner(C, X), t*24**power))
            require(Q(norm_sum, 24*inner(A,A)**2) <= moments[0], "first moment")
            for power, z in [(4, Q(5)), (6, Q(2)+Q(2,9)+Q(1,4))]:
                bound = z*Q(trace(C)**2, 9*t)
                require(moments[0]**power <= moments[power-1] <= bound <= z*Q(2,9),
                        "spectral and rank bounds")
            cases += 1
    test = [[0, 2], [2, 0]]
    equal(quadratic_norm(test), 16, "trace norm determinant")
    negative("trace norm determinant", equal, inner(test, test), 16, "trace norm determinant")
    print(f"Compression  S4 tensor block dimension=9  rank-two cases={cases}  moments=1..6")


def check_twirl():
    # Nonabelian W_3. Construct explicitly the diagonal Gram translation in (9).
    n = 3
    elements = list(permutations(range(n)))
    hs = [switch(g) for g in elements]
    base = [a + tuple(n+j for j in b) for a in elements for b in elements]
    W = base + [compose(g, hs[0]) for g in base]
    index = {x: i for i, x in enumerate(W)}
    equal(len(index), 72, "wreath product size")
    weights = [1+(i*i+2*i) % 13 for i in range(len(W))]
    totals = [0]*len(W)
    for x in W:
        for j, g in enumerate(W):
            totals[j] += weights[index[compose(x, g)]]
            for h in hs:
                equal(compose(x, compose(g,h)), compose(compose(x,g), h), "translation commute")
    equal(totals, [sum(weights)]*len(W), "translated diagonal")
    negative("translated diagonal", equal, [v-w for v,w in zip(totals,weights)],
             [sum(weights)]*len(W), "translated diagonal")
    print("Translation  W3 size=72  left and right actions and diagonal normalization verified")


# A closed four-address subspace in S4. The two hidden swaps act by XOR 1 or 2.
G4 = tuple(range(4))
LABELS = tuple(range(8))
PATHS = tuple(product(G4, repeat=3))
H = (1, 2)


def walsh(row, col):
    v = row & col
    return -1 if v in (1, 2) else 1


def gate(row, col, history):
    # Label-dependent signed Walsh matrix, denominator two omitted.
    shift = (sum(history)+history[-1]//2) % 4
    return walsh(row ^ shift, (col+history[-1]) % 4) * walsh(row, history[0] % 4)


def vector(z, y, i):
    # Initial uniform amplitudes, two intermediate gates, then a gate giving
    # classical bit i and a qubit. The common vector denominator is 16.
    s = gate(z[1], z[0], y[:1])*gate(z[2], z[1], y[:2])
    return tuple(s*gate(2*i+r, z[2], y) for r in (0, 1))


def query_address(y, i, r):
    return (y[0] + y[-1]//2 + 2*i + r) % 4


def effect(v, y, i, table):
    # A fourth measured query controlled by the qubit, accepting when the
    # first label reappears and the qubit passes the plus test.
    return sum(v[r] for r in (0, 1) if table[query_address(y, i, r)] == y[0])


def direct(table):
    # Independently evolve subnormalized amplitude vectors, branching on labels.
    states = {(): (1, 1, 1, 1)}
    for _ in range(3):
        out = {}
        for hist, vec in states.items():
            for value in sorted(set(table)):
                y = hist + (value,)
                out[y] = tuple(sum(gate(b, x, y)*vec[x] for x in G4 if table[x] == value)
                               for b in G4)
        states = out
    equal(sum(dot(v, v) for v in states.values()), 256, "adaptive probability mass")
    return sum(effect(v[2*i:2*i+2], y, i, table)**2
               for y, v in states.items() for i in (0, 1))


def good(path, h, prefix):
    seen = set(path).union(prefix)
    return not any((x ^ h) in seen for x in seen)


def cosets(h):
    return tuple(u for u in G4 if u < (u ^ h))


def completions(h, fixed, forbidden=()):
    reps = cosets(h)
    missing = [u for u in reps if u not in fixed]
    free = sorted(set(LABELS).difference(fixed.values(), forbidden))
    for ls in permutations(free, len(missing)):
        t = dict(fixed)
        t.update(zip(missing, ls))
        yield tuple(t[min(x, x ^ h)] for x in G4)


def auxiliary_interference(h, prefix):
    """Compute each nonempty mask by the two-table construction of Section 4.

    Marginalize unused labels. The reference completion is averaged explicitly,
    then moving cosets are relabelled. The first table is indexed by addresses,
    and the second by the equality pattern of the orbit representative.
    """
    result = [Q(0)]*8
    unchanged = [Q(0)]*8
    for bits in range(1, 8):
        mask = [j for j in range(3) if bits & (1 << j)]
        d = len(mask)
        for tail in product(G4, repeat=d-1):
            base = (0,) + tail
            if not good(base, h, ()):
                continue
            keys = sorted(set(base))
            for w in product(G4, repeat=3-d):
                fixed = sorted(set(w).union(prefix))
                if not good(fixed,h,()) or len(fixed)+len(keys) > 2:
                    continue
                # Enumerate the joint marginal of the two disjoint label tables.
                fresh = sorted(set(fixed).difference(prefix))
                pool = sorted(set(LABELS).difference(prefix))
                laws = list(permutations(pool, len(fresh)+len(keys)))
                for sample in laws:
                    f0 = dict(zip(fresh, sample))
                    if prefix:
                        f0[0] = 0
                    f1 = dict(zip(keys, sample[len(fresh):]))
                    y = interleave(mask, tuple(f1[x] for x in base), tuple(f0[u] for u in w))
                    known = {min(u,u ^ h): label for u,label in f0.items()}
                    references = list(completions(h, known, f1.values()))
                    weight = Q(1, len(laws)*len(references))
                    for ref in references:
                        for g in G4:
                            x = tuple(u ^ g for u in base)
                            xh = tuple(u ^ h for u in x)
                            if any(u in fixed for u in x+xh):
                                continue
                            fx = list(ref)
                            for u in keys:
                                fx[u ^ g] = fx[u ^ g ^ h] = f1[u]
                            left, right = interleave(mask,x,w), interleave(mask,xh,w)
                            equal(tuple(fx[u] for u in left), y, "left history")
                            equal(tuple(fx[u] for u in right), y, "right history")
                            for i in (0,1):
                                v, t = vector(left,y,i), vector(right,y,i)
                                result[bits] += weight*effect(v,y,i,fx)*effect(t,y,i,fx)
                                unchanged[bits] += weight*effect(v,y,i,ref)*effect(t,y,i,ref)
    return result, unchanged


def exhaustive_paths():
    h1, h2 = [switch(a) for a in permutations(range(2))]
    elements = [tuple(range(4)), h1, h2, compose(h1, h2)]
    for u, v in product(G4, repeat=2):
        equal(compose(elements[u], elements[v]), elements[u ^ v], "XOR subspace")
    # The common denominator for the final outcome is 16^2 times two.
    num_tables = 0
    missed = []
    relabelling_witnesses = []
    for prefix in ((), (0,)):
        for h in H:
            mass = total = killed = 0
            by_mask = [0]*8
            prior = {0: 0} if prefix else {}
            tables = list(completions(h, prior))
            for table in tables:
                num_tables += 1
                paths = defaultdict(list)
                for z in PATHS:
                    y = tuple(table[x] for x in z)
                    for i in (0, 1):
                        amp = vector(z, y, i)
                        paths[y, i].append((z, amp, effect(amp, y, i, table)))
                equal(sum(dot(a,a) for vals in paths.values() for _,a,_ in vals),
                      256, "singleton normalization")
                exact = direct(table)
                pairs = sum(v*w for vals in paths.values() for _,_,v in vals for _,_,w in vals)
                equal(pairs, exact, "pair expansion")
                diagonal = sum(v*v for vals in paths.values() for _,_,v in vals)
                if diagonal != exact:
                    missed.append((diagonal, exact))
                total += exact
                for (y, i), vals in paths.items():
                    for z, amp, v in vals:
                        if not good(z, h, prefix):
                            killed += dot(amp,amp)
                        for zz, aa, w in vals:
                            mask = tuple(j for j in range(3) if z[j] != zz[j])
                            equal(zz, tuple((x ^ h) if j in mask else x for j,x in enumerate(z)),
                                  "address mask")
                            fixed = set(prefix).union(z[j] for j in range(3) if j not in mask)
                            moving = [z[j] for j in mask]
                            test = (good(fixed, h, ()) and good(moving, h, ()) and
                                    all(x not in fixed and (x ^ h) not in fixed for x in moving))
                            equal(test, good(z,h,prefix) and good(zz,h,prefix), "mask conditions")
                            if good(z,h,prefix) and good(zz,h,prefix):
                                mass += v*w
                                by_mask[sum(1 << j for j in mask)] += v*w
            via_reference, unchanged = auxiliary_interference(h, prefix)
            expected = [Q(v,len(tables)) for v in by_mask]
            equal(via_reference[1:], expected[1:], "fixed label reuse")
            if unchanged[1:] != expected[1:]:
                relabelling_witnesses.append((unchanged[1:],expected[1:]))
            # A null table has one distinct label per address. For the first
            # conflict check enumerate every null table extending the prefix.
            null = [((0,)+t) for t in permutations(LABELS[1:],3)] if prefix else list(permutations(LABELS,4))
            # Singleton paths have equal weights for these gates. A separate
            # biased experiment below tests label-dependent stopping probabilities.
            equal(Q(killed, 256*len(tables)), Q(sum(not good(z,h,prefix) for z in PATHS),64),
                  "measured conflict probability")
            def first_conflict(table):
                # A genuine feedback rule, including deterministic repeats.
                successes = 0
                for seed in G4:
                    z = [seed]
                    for step in (1,2):
                        z.append((table[z[-1]] + seed*step + step) % 4)
                    successes += int(not good(z, h, prefix))
                return successes
            equal(Q(sum(map(first_conflict, tables)), len(tables)),
                  Q(sum(map(first_conflict, null)), len(null)), "first conflict coupling")
            print(f"Paths  old={len(prefix)}  h={h}  acceptance={Q(total,512*len(tables))}"
                  f"  good-pair contribution={Q(mass,512*len(tables))}")
    require(bool(missed), "coherence witness exists")
    negative("pair expansion", equal, *missed[0], "pair expansion")
    require(bool(relabelling_witnesses), "nonzero effect of suffix reassignment")
    negative("fixed label reuse", equal, *relabelling_witnesses[0], "fixed label reuse")
    equal(num_tables, 126, "table count")
    print("Pair sums  126 conditional table cases  28 mask comparisons with auxiliary completions")


def interleave(mask, x, w):
    a, b = iter(x), iter(w)
    return tuple(next(a) if j in mask else next(b) for j in range(3))


def check_columns():
    # Vary the slot mask, orbit, and all moving-label assignments for one fixed
    # first table. Sum over unchanged singleton addresses before testing diagonality.
    grams = 0
    cropped = []
    for bits in range(1, 8):
        mask = [j for j in range(3) if bits & (1 << j)]
        d = len(mask)
        total = Q(0)
        for tail in product(G4, repeat=d-1):
            base = (0,) + tail
            orbit = [tuple(x ^ g for x in base) for g in G4]
            unique = sorted(set(base))
            patterns = list(permutations(range(4,8), len(unique)))
            for labels in patterns:
                tab = dict(zip(unique, labels))
                moved_labels = tuple(tab[x] for x in base)
                gram = [[0]*4 for _ in G4]
                restricted = [[0]*4 for _ in G4]
                for w in product(G4, repeat=3-d):
                    y = interleave(mask, moved_labels, w)
                    for i in (0, 1):
                        cols = [vector(interleave(mask,x,w), y, i) for x in orbit]
                        for g, u in enumerate(cols):
                            for f, v in enumerate(cols):
                                gram[g][f] += dot(u,v)
                                if all(z not in w for z in orbit[g]+orbit[f]):
                                    restricted[g][f] += dot(u,v)
                require(all(g == f or gram[g][f] == 0 for g,f in product(G4,repeat=2)),
                        "orbit Gram diagonal")
                cropped.extend(restricted[g][f] for g,f in product(G4,repeat=2)
                               if g != f and restricted[g][f])
                total += Q(trace(gram), 256*len(patterns))
                grams += 1
        equal(total, 1, "auxiliary mass")
    require(bool(cropped), "cropping witness exists")
    negative("orbit Gram diagonal", equal, cropped[0], 0, "orbit Gram diagonal")
    print(f"Auxiliary tables  masks=7  diagonal Gram matrices={grams}  premature restriction detected")


def check_completion():
    # Exhaustive conditional injection laws on 8 addresses and 4 cosets.
    # Two previously fixed or moving labels may be reused many times.
    alphabet = set(range(16))
    cases = 0
    for old in range(3):
        for d in range(1, 5-old):
            known = tuple(range(old))
            moved = tuple(range(9,9+d))
            remaining = 4-old-d
            pool = sorted(alphabet.difference(known, moved))
            law = Counter()
            for sample in permutations(pool, 4-old):
                # Reassign the first d free cosets, keeping other labels.
                law[known + moved + sample[d:]] += 1
            target = Counter({known + moved + rest: 1 for rest in permutations(pool, remaining)})
            factor = factorial(len(pool)-remaining)//factorial(len(pool)-remaining-d)
            equal(law, Counter({x: v*factor for x,v in target.items()}), "suffix completion law")
            cases += 1
            if (old,d) == (1,2):
                # Wrong model: the reference can also use the two moving labels.
                wrong_pool = sorted(alphabet.difference(known))
                wrong = {known + moved + rest for rest in permutations(wrong_pool, remaining)}
                negative("suffix completion law", equal, wrong, set(target), "suffix completion law")
    print(f"Suffix  conditional label laws={cases}  all reference completions enumerated")


def check_revisit():
    # Square (12) after Cauchy-Schwarz. Enumerate arbitrary nonuniform masses,
    # with a suffix allowed to focus both memory dimensions on one coset.
    count = 0
    for weights in product(range(5), repeat=4):
        if not sum(weights):
            continue
        pair_mass = []
        for h in H:
            paired = sum(weights[u]*weights[u ^ h] for u in G4)
            pair_mass.append(paired)
            for split in range(3):
                gc = dict(zip(cosets(h), (split, 2-split)))
                g = [gc[min(u,u ^ h)] for u in G4]
                equal(sum(g), 4, "coset multiplicity")
                # Use unit weight on occupied cosets, at most sqrt(g).
                a, b = [weights[u]*weights[u ^ h]*int(gc[u] > 0) for u in cosets(h)]
                # (2 sqrt(a) + 2 sqrt(b))^2 <= 4 paired.
                rhs = paired - a - b
                require(rhs >= 0 and 4*a*b <= rhs*rhs, "revisit bound")
                count += 1
        require(sum(pair_mass) <= sum(weights)**2, "distinct partner bound")
    negative("coset multiplicity", equal, sum(g), 2, "coset multiplicity")
    print(f"Revisit bound  weighted cases={count}")


def partition_number(n):
    a = [1]+[0]*n
    for part in range(1,n+1):
        for j in range(part,n+1):
            a[j] += a[j-part]
    return a[n]


def finite_bound(n, q, k, batches, bits):
    # Certify the two terms of (2) are each <= 2^(-bits-1), without roots.
    m, p, D = factorial(n), partition_number(n), 1 << q
    T = k*batches
    c = batches << (k+bits+1)
    require(c**8 * D * p*p <= m, "eighth-power certificate")
    require((c * 9*k*T)**2 * D <= m, "suffix certificate")


def check_certificates():
    for n, q, k, batches, bits in [(128,100,12,128,16),(256,512,48,256,48),
                                    (512,1500,100,512,120)]:
        finite_bound(n,q,k,batches,bits)
        print(f"Bound n={n}  q={q}  k={k}  R={batches}  mean L1 <= 2^-{bits}")
    negative("eighth-power certificate", finite_bound, 128, 720, 12, 128, 16)


def main():
    print("PC-11598 | exact finite checks")
    check_walk()
    check_rank()
    check_twirl()
    exhaustive_paths()
    check_columns()
    check_completion()
    check_revisit()
    check_certificates()
    require(len(set(rejected)) >= 5, "minimum negative controls")
    for j, name in enumerate(rejected, 1):
        print(f"Negative {j:02d} rejected | {name}")
    print(f"PASS | {len(rejected)} negative controls failed as required")


if __name__ == "__main__":
    main()
