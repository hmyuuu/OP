#!/usr/bin/env python3
"""Exact checker for the restricted PC-859 theorem in proof.md. Python 3.9+."""
import os
import sys
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, gcd

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


P = range(8)
BITS = (0, 1)
GROUPS = ("C8", "C4xC2", "D8", "Q8", "E8")
# Only a common denominator for constants. Free parameters range over R/Z.
D = 2**16 * 3**4 * 5**2 * 7**2
HALF = D // 2


def mul(g, x, y):
    if g == "C8":
        return (x + y) % 8
    if g == "E8":
        return x ^ y
    a, b = x % 4, x // 4
    c, d = y % 4, y // 4
    if b and g != "C4xC2":
        c = -c
    return (a + c + (2*b*d if g == "Q8" else 0)) % 4 + 4*(b ^ d)


TABLE = {g: [tuple(mul(g, i, j) for j in P) for i in P] for g in GROUPS}


def check_groups():
    for g, t in TABLE.items():
        check(t[0] == tuple(P) and all(t[i][0] == i and set(t[i]) == set(P)
                                      for i in P), g + " identity or permutation")
        check(all(t[t[i][j]][k] == t[i][t[j][k]]
                  for i, j, k in product(P, repeat=3)), g + " associativity")

    # Sylow 2-subgroup: independent child swaps in the depth-three binary tree.
    G = [tuple(i ^ ((a >> (i//2)) & 1) ^ (2*((b >> (i//4)) & 1)) ^ (4*c)
               for i in P) for a, b, c in product(range(16), range(4), BITS)]
    index = {p: i for i, p in enumerate(G)}
    check(len(index) == 128 and G[0] == tuple(P), "Sylow group")
    M = [[index[tuple(p[i] for i in q)] for q in G] for p in G]
    level = {frozenset({0})}
    minimal = []
    sizes = [1]
    for _ in range(7):
        new = set()
        for h in level:
            for i in range(1, 128):
                if i in h or M[i][i] not in h:
                    continue
                coset = frozenset(M[i][j] for j in h)
                if min(coset) == i and all(M[j][i] in coset for j in h):
                    new.add(h | coset)
        level = new
        sizes.append(len(level))
        for h in level:
            if len({G[i][0] for i in h}) == 8 and not any(k <= h for k in minimal):
                minimal.append(h)
    count = Counter()
    for h in minimal:
        if len(h) == 8:
            # Identify the regular group by an actual isomorphism.
            elems = [next(i for i in h if G[i][0] == j) for j in P]
            t = [[G[i][j] for j in P] for i in elems]
            n2 = sum(t[i][i] == 0 for i in P)
            g = {2: ("C8" if any(t[t[i][i]][t[i][i]] != 0 for i in P) else "Q8"),
                 4: "C4xC2", 6: "D8", 8: "E8"}[n2]
            def is_iso(p):
                return all(t[p[i]][p[j]] == p[TABLE[g][i][j]] for i in P for j in P)
            check(any(is_iso((0,) + v) for v in permutations(range(1, 8))), g)
            count[g] += 1
        else:
            check(len(h) == 32, "unexpected action")
            check(all((G[i][j] ^ 1) == G[i][j ^ 1] for i in h for j in P),
                  "pair partition")
            check(all(any(G[i][a] == (a ^ 1) and G[i][j] == j for i in h)
                      for a in range(0, 8, 2) for j in P if j//2 != a//2),
                  "identical external rows")
            count["order32"] += 1
    check(sum(all((j in S) != ((j ^ 1) in S) for j in P)
              for S in combinations(P, 4) if 0 in S) == 8, "pair split count")
    print("Sylow subgroup counts by order 1,...,128:", *sizes)
    print("Minimal transitive actions:", *(g + "=" + str(count[g])
                                          for g in GROUPS + ("order32",)))
    check(sizes == [1, 43, 167, 215, 111, 31, 7, 1], "subgroup counts")
    check([count[g] for g in GROUPS + ("order32",)] == [4, 10, 14, 2, 2, 3],
          "transitive counts")


def parameters(g):
    delta = [[row.index(j) for j in P] for row in TABLE[g]]
    inv = [row[0] for row in delta]
    reps = sorted({min(i, inv[i]) for i in range(1, 8)})
    def edge(i, a, j, b):
        if a != b:
            return (delta[i][j] if a == 0 else delta[j][i]) - 1
        return 7 + a*len(reps) + reps.index(min(delta[i][j], delta[j][i]))
    n = 7 + 2*len(reps)
    # Independently verify the partition by orbits on undirected intersite edges.
    seen = {}
    for i, j in permutations(P, 2):
        for a, b in product(BITS, repeat=2):
            label = edge(i, a, j, b)
            orb = min(tuple(sorted(((p[i], a), (p[j], b)))) for p in TABLE[g])
            check(seen.setdefault(label, orb) == orb, "edge orbit")
    check(set(seen) == set(range(n)) and len(set(seen.values())) == n, "labels")
    return edge, n


def ordered(clauses):
    return sorted(set(clauses), key=lambda L: (len(L), sum(sum(map(abs, f)) for f in L), L))


def tests(g, edge, n, cuts=None, max_weight=8, pair=None):
    # Each generated clause is necessary. It is safe to skip any row or cut.
    for S in combinations(P, 4):
        if cuts is not None and S not in cuts:
            continue
        if pair is None:
            if any(tuple(sorted(p[i] for i in S)) < S for p in TABLE[g]):
                continue
        elif any(TABLE[g][pair][i] not in S for i in S):
            continue
        T = [j for j in P if j not in S]
        cols = [[edge(i, a, j, b) for i in S for a in BITS] for j in T for b in BITS]
        for w in range(1, max_weight + 1):
            for pos in combinations(P, w):
                for tail in product((1, -1), repeat=w-1):
                    u = [0]*8
                    for k, s in zip(pos, (1,) + tail):
                        u[k] = s
                    if pair is not None and not paired(g, S, u, pair):
                        continue
                    L = set()
                    for col in cols:
                        f = [0]*n
                        for k in pos:
                            f[col[k]] += u[k]
                        if any(f):
                            if next(x for x in f if x) < 0:
                                f = [-x for x in f]
                            L.add(tuple(f))
                    yield S, u, tuple(sorted(L))


def paired(g, S, u, z):
    return all(u[2*k+a] == u[2*S.index(TABLE[g][z][i])+a]
               for k, i in enumerate(S) for a in BITS)


def quotient(g, edge, n, z):
    check(z and TABLE[g][z][z] == 0, "involution")
    return ordered(L for _, _, L in tests(g, edge, n, pair=z))


def universe(n):
    return [((0,)*n,) + tuple(tuple(int(i == j) for j in range(n)) for i in range(n))]


def split(X, t, v):
    """Solve t dot y + v/D = 1/2 on a parameter torus by unimodular operations."""
    rows = list(X[1:])
    t = list(t)
    i = min((k for k, a in enumerate(t) if a), key=lambda k: abs(t[k]))
    u = t[i]
    while any(a % u for a in t):
        j = next(j for j, a in enumerate(t) if a % u)
        q = t[j] // u
        rows[j] = tuple(a-q*b for a, b in zip(rows[j], rows[i]))
        t[j] -= q*u
        i, u = j, t[j]
    check(D % u == 0 and (HALF-v) % u == 0, "increase constant denominator")
    p = rows[i]
    free = tuple(tuple(x-(a//u)*y for x, y in zip(r, p)) if a else r
                 for j, (r, a) in enumerate(zip(rows, t)) if j != i)
    for k in range(abs(u)):
        root = (HALF-v + k*D) // u
        c = tuple((x + root*y) % D for x, y in zip(X[0], p))
        yield (c,) + free


def solve(clauses, initial, name=None):
    """Intersection of a union of affine tori with a conjunction of disjunctions."""
    forms = sorted({f for L in clauses for f in L})
    ids = {f: i for i, f in enumerate(forms)}
    sparse = [tuple((i, a) for i, a in enumerate(f) if a) for f in forms]
    clauses = [tuple(ids[f] for f in L) for L in clauses]
    done, seen = set(), set()

    def visit(X, start):
        if X in seen:
            return
        seen.add(X)
        cache = {}
        first = best = None
        for j in range(start, len(clauses)):
            options = {}
            for idx in clauses[j]:
                if idx not in cache:
                    e = sparse[idx]
                    v = sum(X[0][i]*a for i, a in e) % D
                    t = tuple(sum(r[i]*a for i, a in e) for r in X[1:])
                    if not any(t):
                        cache[idx] = (v == HALF)
                    else:
                        if next(b for b in t if b) < 0:
                            t, v = tuple(-b for b in t), (-v) % D
                        cache[idx] = (t, v)
                option = cache[idx]
                if option is True:
                    break
                if option is not False:
                    options[option] = idx
            else:
                if not options:
                    return
                if first is None:
                    first = j
                cost = sum(gcd(*t) for t, v in options)
                if best is None or cost < best:
                    best, chosen = cost, options
                if best == 1 or j-first >= 12:
                    break
        if first is None:
            done.add(X)
        else:
            for t, v in sorted(chosen):
                original = forms[chosen[t, v]]
                children = list(split(X, t, v))
                check(len(children) == gcd(*t), "incomplete root set")
                for child in children:
                    check(sum(a*b for a, b in zip(child[0], original)) % D == HALF
                          and all(sum(a*b for a, b in zip(row, original)) == 0
                                  for row in child[1:]), "branch substitution")
                    visit(child, first)

    for X in initial:
        visit(X, 0)
    if name:
        print(" ", name, "clauses", len(clauses), "visited", len(seen),
              "surviving families", len(done), flush=True)
    return sorted(done)


def standard(X):
    # Only use an available unit pivot. Failure just forgoes a symmetry saving.
    rows = list(X)
    k = 1
    for j in range(len(rows[0])):
        if k == len(rows):
            break
        if not any(r[j] for r in rows[k:]):
            continue
        i = next((i for i in range(k, len(rows)) if abs(rows[i][j]) == 1), None)
        if i is None:
            return None
        rows[k], rows[i] = rows[i], rows[k]
        p = rows[k]
        if p[j] < 0:
            p = rows[k] = tuple(-a for a in p)
        for i, r in enumerate(rows):
            if i != k and r[j]:
                v = tuple(a - r[j]*b for a, b in zip(r, p))
                rows[i] = v if i else tuple(a % D for a in v)
        k += 1
    return tuple(rows)


def symmetries(g, edge, n):
    t = TABLE[g]
    out = []
    for tail in permutations(range(1, 8)):
        p = (0,) + tail
        if any(p[t[i][j]] != t[p[i]][p[j]] for i in P for j in P):
            continue
        if g == "E8" and {p[1], p[2]} != {1, 2}:
            continue
        for s in BITS:
            b = [None]*n
            for i, a, c in product(range(1, 8), BITS, BITS):
                b[edge(0, a, i, c)] = edge(0, a^s, p[i], c^s)
            check(sorted(b) == list(range(n)), "symmetry")
            out.append(b)
    return out


def representatives(families, perms):
    seen, out = set(), []
    for X in families:
        key = standard(X)
        if key is not None and key in seen:
            continue
        out.append(X)
        for p in perms:
            key = standard(tuple(tuple(r[i] for i in p) for r in X))
            if key is not None:
                seen.add(key)
    print("   retained after symmetries", len(out), flush=True)
    return out


# Optional short lists of necessary tests, chosen to limit branching. Indices
# address recomputed clauses, never solver results or precomputed assignments.
CYCLIC = (
    (0,1,2,3,4,8,10,11,14,15,16,17,26,27,32,33,54,55,68,69,76,77,78,79,97,98,110,250,259),
    (0,1,2,3,10,14,40,42,44,48,49,50,51,52,53,56,57,60,61,62,63,68,69,70,71,81,83,
     86,87,88,90,96,98,104,105,106,107,113,116,128,129,136,138,140,141,143,144,148,
     149,152,344,345,346,347,392,393,394,395))
DIHEDRAL = (
    (0,2,3,4,10,11,14,18,22,46,47,54,55,88,89,90,92,94,95,96,97),
    (0,2,4,14,18,22,46,47,54,55,88,89,90,94,95,96,97),
    (0,1,2,3,4,5,20,21,26,27,28,29,42,43,44,48,49,52,54,55,56,60,61,64,90,91,92,93,96))


def rule_out_perfect(g, edge, n):
    z = 4 if g == "C8" else 2
    perms = symmetries(g, edge, n)
    X = solve(quotient(g, edge, n, z), universe(n), "paired differences")
    X = representatives(X, perms)
    fixed = {S for S in combinations(P, 4) if all(TABLE[g][z][i] in S for i in S)}
    if g == "C8":
        even = {(0, 2, 4, 6)}
        bins = [even, fixed-even]
        lists = CYCLIC
    elif g == "D8":
        bins = [{(0, 2, 4, 6)}, {(0, 2, 5, 7)}, {(0, 1, 2, 3)}]
        lists = DIHEDRAL
    else:
        bins = [fixed]
        lists = [(0,1,4,5,6,10,11,18,19,20,21,22,23,26,27)
                 if g == "C4xC2" else (0,2,3,4,9,11)]
    for cuts, indices in zip(bins, lists):
        A = ordered(L for S, u, L in tests(g, edge, n, cuts) if not paired(g, S, u, z))
        X = solve([A[i] for i in indices], X, "invariant cuts")
        if X:
            X = representatives(X, perms)
    if g == "D8":
        for a in (4, 5):
            X = solve(quotient(g, edge, n, a), X, "reflection " + str(a))
    if X:
        L = ordered(L for S, u, L in tests(g, edge, n, max_weight=5) if S not in fixed)
        X = solve(L, X, "other cuts")
    check(not X, "unresolved family for " + g)


# For E8, omit two possible bad planes. Every test below is for a required cut.
OMIT = {(0, 3, 4, 7), (0, 3, 5, 6)}


def quarters(points, sparse):
    """Evaluate sparse equations mod 4 using two bits per entry, packed across points."""
    check(points and all(len(x) == 1 and all(4*a % D == 0 for a in x[0])
                         for x in points), "unfixed phase or non-quarter")
    columns = []
    for col in zip(*(x[0] for x in points)):
        columns.append(tuple(sum(1 << i for i, a in enumerate(col)
                                 if ((4*a//D) >> b) & 1) for b in BITS))
    alive = (1 << len(points))-1
    masks = {}
    for clause in sparse:
        hit = 0
        for f in clause:
            if f not in masks:
                low = high = 0
                for i, sign in f:
                    a, b = columns[i]
                    # -x mod 4 toggles the high bit iff the low bit is 1.
                    if sign == -1:
                        b ^= a
                    high ^= b ^ (low & a)
                    low ^= a
                masks[f] = high & ~low  # 2 mod 4
            hit |= masks[f]
            if hit & alive == alive:
                break
        alive &= hit
        if not alive:
            break
    return alive


def rule_out_33(edge, n):
    g = "E8"
    orbits = Counter()
    for S in combinations(P, 4):
        if 0 not in S:
            continue
        cuts = set()
        for z in P:
            side = {i ^ z for i in S}
            cuts.add(tuple(sorted(side if 0 in side else set(P)-side)))
        orbits[len(cuts)] += 1
        check((len(cuts) == 1) == (S[1] ^ S[2] == S[3]), "plane test")
    check(orbits == {1: 7, 4: 28}, "E8 cut orbits")
    X = universe(n)
    for z in (1, 2):
        check(all(any((i ^ z) not in S for i in S) for S in OMIT), "bad quotient cut")
        X = solve(quotient(g, edge, n, z), X, "paired differences " + str(z))
    X = representatives(X, symmetries(g, edge, n))
    # All 2-form tests on the five required planes. On other cuts we use
    # only forms with coefficients in {-1,0,1}, checked independently below.
    plane, other = set(), set()
    for S, u, L in tests(g, edge, n):
        check(S[0] == 0, "translation representative")
        if S in OMIT:
            continue
        if S[1] ^ S[2] == S[3]:
            if len(L) <= 2:
                plane.add(L)
        else:
            other.add(L)
    plane = ordered(plane)
    sparse = [tuple(tuple((i, a) for i, a in enumerate(f) if a) for f in L)
              for L in ordered(other)]
    check(all(abs(a) == 1 for L in sparse for f in L for i, a in f), "sign coefficient")
    # Discard equations true throughout all input tori, to reduce the search.
    def automatic(L, x):
        return any(sum(a*b for a, b in zip(f, x[0])) % D == HALF
                   and all(sum(a*b for a, b in zip(f, r)) == 0 for r in x[1:]) for f in L)
    active = [L for L in plane if not all(automatic(L, x) for x in X)]
    counts = Counter()
    for x in X:
        points = solve(active, [x])
        counts[len(points)] += 1
        if points:
            check(not quarters(points, sparse), "possible 33-cut E8 point")
    print("  plane clauses", len(plane), "active", len(active),
          "points per family", dict(counts))
    print("  nonplane clauses", len(sparse), "survivors 0")
    check(counts == {1024: 60}, "unexpected plane census")


# One bit of the mask per parameter, in the same order as parameters().
WITNESS = {"C8": 10907, "C4xC2": 4410, "D8": 19027, "Q8": 2362, "E8": 17679}


def rank_profile(g, mask):
    edge, n = parameters(g)
    check(0 <= mask < 2**n, "witness range")
    result = {}
    for S in combinations(P, 4):
        if 0 not in S:
            continue
        basis = {}
        for j in P:
            if j in S:
                continue
            for b in BITS:
                v = sum(1 << (2*k+a) for k, i in enumerate(S) for a in BITS
                        if mask >> edge(i, a, j, b) & 1)
                while v and v.bit_length() in basis:
                    v ^= basis[v.bit_length()]
                if v:
                    basis[v.bit_length()] = v
        result[S] = len(basis)
    return result


def require_score(g, mask, score):
    profile = rank_profile(g, mask)
    actual = sum(r == 8 for r in profile.values())
    check(actual == score, "%s mask %d achieves %d, claimed %d" % (g, mask, actual, score))
    return {"".join(map(str, S)): r for S, r in profile.items() if r < 8}


def controls():
    # Exercise a nonprimitive split and a contradictory second equation.
    half_roots = solve([((2,),)], universe(1))
    check(half_roots == [((D//4,),), ((3*D//4,),)], "lost a root")
    check(not solve([((1,),)], half_roots), "incompatible constraints")
    # An odd denominator and a gcd pivot with no unit among the input entries.
    roots = solve([((3,),)], universe(1))
    check([x[0][0] for x in roots] == [D//6, D//2, 5*D//6], "odd factor")
    check(len(solve([((6, 10),)], universe(2))) == 2, "gcd branches")
    # Independent scalar check of signed bit-parallel addition over all 4^3 inputs.
    pts = [(tuple(a*(D//4) for a in r),) for r in product(range(4), repeat=3)]
    for s in product((-1, 0, 1), repeat=3):
        f = tuple((i, a) for i, a in enumerate(s) if a)
        expected = sum(1 << i for i, x in enumerate(pts)
                       if sum(a*b for a, b in zip(s, x[0])) % D == HALF)
        check(quarters(pts, [(f,)]) == expected, "bit-parallel addition")
    print("Positive controls: roots, gcd, packed mod-4 arithmetic PASS")
    try:
        require_score("C8", WITNESS["C8"], 35)
    except ValueError as exc:
        check("achieves 34, claimed 35" in str(exc), "wrong rejection")
        print("Negative control rejected:", exc)
    else:
        raise ValueError("false 35-cut claim accepted")


def cycle_type(p):
    seen = set()
    lens = []
    for i in P:
        k = 0
        while i not in seen:
            seen.add(i)
            i = p[i]
            k += 1
        if k:
            lens.append(k)
    return tuple(sorted(lens, reverse=True))


def check_traces():
    # One representative of each conjugacy class. Reject by a power and
    # two small-support permutations with different normalized traces.
    reps, small = {}, {}
    for p in permutations(P):
        t = cycle_type(p)
        reps.setdefault(t, p)
        if t.count(1) >= 4:
            small[p] = len(t)
    allowed = set()
    for t, p in reps.items():
        q = p
        while q != tuple(P):
            if any(small.get(tuple(q[i] for i in a), v) != v for a, v in small.items()):
                break
            q = tuple(p[i] for i in q)
        else:
            allowed.add(t)
    check(allowed == {(1,)*8, (2,)*4, (3,3,1,1), (4,4), (6,2), (7,1), (8,)},
          "unexpected trace test")
    check(40320 == 2**7 * 3**2 * 5 * 7, "factorization")
    check(2**3 * 3 * 7 == 168, "order bound")
    # Cyclotomic condition for |sum m_i zeta^i|=1.
    spectra = []
    for m in product(range(5), repeat=5):
        if sum(m) != 4:
            continue
        c = [sum(m[i]*m[(i+j) % 5] for i in range(5)) for j in range(5)]
        c[0] -= 1
        if len(set(c)) == 1:
            spectra.append(m)
    check(len(spectra) == 5 and all(max(m) == 1 for m in spectra), "fifth roots")
    print("Permutation trace test:", len(reps), "types,", len(allowed),
          "survive including identity. Fifth-root spectra:", len(spectra))


def check_gap(g, edge, n):
    # For fixed column j,b the squared norm is maximal with all row signs +1.
    norm2 = 0
    for S in combinations(P, 4):
        for j in P:
            if j in S:
                continue
            for b in BITS:
                c = Counter(edge(i, a, j, b) for i in S for a in BITS)
                norm2 = max(norm2, sum(x*x for x in c.values()))
    check((n+1)**2 * norm2**n < 2**72, "minor bound")
    print("  maximum squared row norm", norm2, "minor bound PASS")


def main():
    controls()
    shadows = [sum((-1)**a * comb(t, a) * comb(8-t, b) * 4**abs(4-a-b)
                   for a in range(t+1) for b in range(9-t)) for t in range(9)]
    check(shadows == [2950, 0, 1110, 0, 390, 0, 150, 0, 6], "shadow baseline")
    print("Two-copy shadow sums times 256:", *shadows)
    check_traces()
    check_groups()
    for g in GROUPS:
        edge, n = parameters(g)
        print(g, "real phase parameters", n, flush=True)
        check_gap(g, edge, n)
        if g == "E8":
            rule_out_33(edge, n)
            optimum = 32
        else:
            rule_out_perfect(g, edge, n)
            optimum = 34
        bad = require_score(g, WITNESS[g], optimum)
        print("  mask", WITNESS[g], "exceptional GF(2) cut ranks", bad)
        print("  sharp number of perfect cuts", optimum, "of 35")
    print("PASS for transitive labelled-bit quadratic phases. Unrestricted PC-859 unresolved.")


if __name__ == "__main__":
    main()
