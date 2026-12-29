#!/usr/bin/env python3
"""Exact checks for the d=13 one-way Bell discrimination proposal.

No arguments: verify the bracket, reductions and controls.
--list: print the 60 six-point representatives as JSON.
--check FILE: verify a proposed solution certificate. See sources.md.
All checks are deterministic and work under python -O. No external files
are read in the default or --list modes. Use trusted, resource-bounded
inputs for polynomial arithmetic.
"""
import argparse
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial

P = 13
F = range(P)
ALL = frozenset(F)
ZERO = (0, 0)
E = (1, 0)
SEVEN = ((0, 0), (0, 1), (0, 3), (1, 12), (1, 4), (1, 8), (2, 1))
EIGHT = ((0, 0), (2, 0)) + tuple((1, j) for j in range(1, P, 2))
SIX = (ZERO, E, (0, 1), (1, 2), (2, 8), (8, 11))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def choose(n, k):
    return factorial(n) // factorial(k) // factorial(n-k)


def sub(a, b):
    return ((a[0]-b[0]) % P, (a[1]-b[1]) % P)


def det(a, b):
    return (a[0]*b[1] - a[1]*b[0]) % P


def differences(labels):
    require(len(set(labels)) == len(labels) and
            all(x in F and y in F for x, y in labels), "invalid labels")
    return {sub(a, b) for a, b in permutations(labels, 2)}


def rows(labels):
    delta = differences(labels)
    return tuple(frozenset(b for a, b in delta if a == k) for k in F)


def direction(v):
    x, y = v
    require(v != ZERO, "zero has no direction")
    return y * pow(x, P-2, P) % P if x else P


def clean(labels):
    return set(range(P+1)) - {direction(v) for v in differences(labels)}


def root_sum_is_zero(exponents):
    # At a primitive 13th root an integer sum vanishes iff all counts agree.
    counts = Counter(e % P for e in exponents)
    return len({counts[j] for j in F}) == 1


def probe_zero(slope, v):
    # delta_0 for the vertical line; otherwise proportional to w^(s*j^2/2).
    a, b = v
    if slope == P:
        return a != 0
    return root_sum_is_zero(b*j + slope*7*(j*j-(j+a)**2) for j in F)


def check_lower():
    require(all(P % i for i in range(2, P)), "prime dimension")
    require((2*7) % P == 1 and choose(5, 2) == 10 < P+1 <= choose(6, 2),
            "pigeonhole counts")
    nonzero = [(a, b) for a in F for b in F if (a, b) != ZERO]
    require(Counter(map(direction, nonzero)) == Counter({k: 12 for k in range(14)}),
            "line partition")
    for v in nonzero:
        require(direction(v) == direction(sub(ZERO, v)), "reversed difference")
        for k in range(14):
            require(probe_zero(k, v) == (k != direction(v)), "wrong probe zero")
    # All Fourier columns orthogonal, and displacement twirl kills off-diagonals.
    for j in F:
        for k in F:
            require(root_sum_is_zero((j-k)*b for b in F) == (j != k), "Fourier")
            if j == k:
                require({(j+a) % P for a in F} == ALL, "shift twirl")
    for d in range(1, P):
        require(not root_sum_is_zero([0, d]), "two-term cancellation")


def upper_test(labels, r):
    # Sufficient test proved in sources.md. An unsuccessful test says nothing.
    d = rows(labels)
    if r not in range(1, P) or not (ALL - {0, r, P-r}) <= d[0]:
        return False
    if not (ALL - {0}) <= d[1] or 0 not in d[2]:
        return False
    # At most two zeros in p_j: every three-point evaluation matrix for
    # the frequencies -r,0,r is invertible (Vandermonde after row scaling).
    if not all(len({(j*r) % P for j in triple}) == 3 for triple in combinations(F, 3)):
        return False
    # Independent verification by expansion of each determinant in Z[w].
    for triple in combinations(F, 3):
        coeff = [0]*P
        for perm in permutations(range(3)):
            inv = sum(perm[i] > perm[j] for i, j in combinations(range(3), 2))
            power = sum(triple[i]*(perm[i]-1)*r for i in range(3))
            coeff[power % P] += (-1)**inv
        if len(set(coeff)) == 1:
            return False
    # A zero constant nearest-neighbour product forbids adjacent support.
    # A nonzero constant forces full support, then the shift-two sum cannot
    # vanish: its terms all equal c^2 times positive real numbers.
    for mask in range(1 << P):
        rot = ((mask << 1) & ((1 << P)-1)) | (mask >> (P-1))
        if not mask & rot and bin(mask).count('1') > P//2:
            return False
    # Check v_j v_{j+1} = |a_{j+1}|^2 a_j conjugate(a_{j+2})
    # as formal monomials. IDs 0..12 name amplitudes, 13..25 conjugates.
    def monomial(j, shift):
        return Counter([j % P, P+(j+shift) % P])
    for j in F:
        if (monomial(j, 1) + monomial(j+1, 1) !=
                monomial(j+1, 0) + monomial(j, 2)):
            return False
    return P-2 > P//2


def frames(labels):
    """Images normalized at an ordered noncollinear triple, det = +1 or -1."""
    for i, j, k in permutations(labels, 3):
        u, v = sub(j, i), sub(k, i)
        d = det(u, v)
        if not d:
            continue
        r, inv = min(d, P-d), pow(d, P-2, P)
        require((r*inv) % P in (1, P-1), "bad frame determinant")
        tail = []
        for t in labels:
            if t not in (i, j, k):
                w = sub(t, i)
                tail.append((det(w, v)*inv % P, r*det(u, w)*inv % P))
        yield (ZERO, E, (0, r)) + tuple(sorted(tail))


def classify():
    # Enumerate normalized frames with 14 directions, using 14-bit masks.
    pts = [(i, j) for i in F for j in F]
    bits = [[1 << direction(sub(a, b)) if a != b else 0 for b in pts] for a in pts]
    passed = set()
    total = 0
    for r in range(1, 7):
        base = (0, P, r)
        pool = [t for t in range(P*P) if t not in base]
        fixed = bits[0][P] | bits[0][r] | bits[P][r]
        m = [fixed | bits[0][t] | bits[P][t] | bits[r][t] for t in range(P*P)]
        for a, b, c in combinations(pool, 3):
            total += 1
            if (m[a] | m[b] | m[c] | bits[a][b] | bits[b][c] | bits[c][a]) == 16383:
                passed.add(tuple(pts[i] for i in base+(a, b, c)))
    require(total == 6*choose(166, 3) == 4491960 and len(passed) == 5040, "frame counts")
    by_area = Counter(frame[2][1] for frame in passed)
    require(by_area == {r: 840 for r in range(1, 7)}, "area counts")
    reps, sizes = [], Counter()
    while passed:
        candidate = next(iter(passed))
        orbit = Counter(frames(candidate))
        require(sum(orbit.values()) == 120 and set(orbit) <= passed, "bad frame coverage")
        require(len(set(orbit.values())) == 1, "stabilizer multiplicity")
        rep = min(orbit)
        require(not clean(rep) and len(differences(rep)) == 30, "incorrect representative")
        sizes[orbit[rep]] += 1
        reps.append(rep)
        passed.difference_update(orbit)
    require(sizes == {1: 24, 2: 36} and len(reps) == 60, "wrong orbit counts")
    covered = sum(n*(2*P**3*(P**2-1)//s) for s, n in sizes.items())
    require(covered == 31004064 and choose(169, 6) == 29581203652, "mass check")
    require(min(reps) == SIX, "example mismatch")
    return sorted(reps)


# Small exact polynomial checker. Monomials are sorted tuples of variable IDs.
# In the univariate quotient, variable 0 denotes the algebraic parameter.
def const(c):
    return {(): Q(c)} if c else {}


def add(*polys):
    out = {}
    for poly in polys:
        for m, c in poly.items():
            out[m] = out.get(m, 0)+c
    return {m: c for m, c in out.items() if c}


def scale(c, poly):
    return {m: c*v for m, v in poly.items()} if c else {}


def mul(a, b):
    out = {}
    for m, c in a.items():
        for n, d in b.items():
            k = tuple(sorted(m+n))
            out[k] = out.get(k, 0)+c*d
    return {m: c for m, c in out.items() if c}


def cmul(z, w):
    a, b = z
    c, d = w
    return add(mul(a, c), scale(-1, mul(b, d))), add(mul(a, d), mul(b, c))


def equations(labels, refutation=False):
    """Real equality system. Real and imaginary overlaps in lexicographic order."""
    var = [{(i,): Q(1)} for i in range(30)]
    c, s = var[:2]
    z = [(const(1), {})]
    for _ in range(6):
        z.append(cmul(z[-1], (c, s)))
    z.extend((a, scale(-1, b)) for a, b in z[6:0:-1])
    eq = [add(mul(c, c), mul(s, s), const(-1)), add(*(a for a, _ in z)),
          add(const(-1), *(mul(x, x) for x in var[2:28]))]
    for a, b in sorted(v for v in differences(labels) if v < sub(ZERO, v)):
        terms = []
        for j in F:
            k = (j+a) % P
            term = cmul((var[2+j], var[15+j]), (var[2+k], scale(-1, var[15+k])))
            terms.append(cmul(term, z[(b*j) % P]))
        eq.extend(add(*part) for part in zip(*terms))
    if refutation:
        eq.extend((add(c, const(Q(-4, 5)), scale(-1, mul(var[28], var[28]))),
                   add(s, scale(-1, mul(var[29], var[29])))))
    return eq


def rational(x):
    require(type(x) in (int, str), "exact rational required")
    return Q(x)


def univar(values):
    require(type(values) is list, "expected coefficient array")
    return {(0,)*i: c for i, c in enumerate(map(rational, values)) if c}


def reduce_mod(f, q):
    lead = max(q, key=len)
    n = len(lead)
    while f and len(max(f, key=len)) >= n:
        m = max(f, key=len)
        f = add(f, mul({m[n:]: -f[m]/q[lead]}, q))
    return f


def evaluate(f, t):
    return sum(c*t**len(m) for m, c in f.items())


def lower_interval(f, lo, hi):
    # Horner with closed rational intervals.
    a = b = Q(0)
    for i in range(max(map(len, f), default=0), -1, -1):
        products = (a*lo, a*hi, b*lo, b*hi)
        w = f.get((0,)*i, 0)
        a, b = min(products)+w, max(products)+w
    return a


def check_probe(labels, record):
    q = univar(record["q"])
    lo, hi = map(rational, record["interval"])
    require(lo < hi and evaluate(q, lo)*evaluate(q, hi) < 0, "no sign change")
    values = [univar(v) for v in record["values"]]
    require(len(values) == 28 and lower_interval(values[0], lo, hi) > Q(4, 5)
            and lower_interval(values[1], lo, hi) > 0, "root orientation")
    products = {(): const(1)}
    def product(m):
        if m not in products:
            products[m] = reduce_mod(mul(product(m[:-1]), values[m[-1]]), q)
        return products[m]
    for i, g in enumerate(equations(labels)):
        require(not add(*(scale(c, product(m)) for m, c in g.items())),
                "nonzero substitution at equation "+str(i))


def sparse(terms):
    result = {}
    for c, ids in terms:
        require(type(ids) is list and all(type(i) is int and 0 <= i < 30 for i in ids),
                "variable ID out of range")
        m = tuple(sorted(ids))
        result[m] = result.get(m, 0)+rational(c)
    return {m: c for m, c in result.items() if c}


def check_identity(eq, record):
    require(len(record["multipliers"]) == len(eq), "wrong number of multipliers")
    result = const(1)
    for g, h in zip(eq, record["multipliers"]):
        result = add(result, mul(g, sparse(h)))
    for w, terms in record["squares"]:
        weight = rational(w)
        require(weight > 0, "nonpositive square weight")
        f = sparse(terms)
        result = add(result, scale(weight, mul(f, f)))
    require(not result, "identity does not vanish")


def check_answer(reps, doc):
    value = doc["f"]
    require(type(value) is int and value in (6, 7), "expected 6 or 7")
    if value == 6:
        i = doc["index"]
        require(type(i) is int and 0 <= i < len(reps), "bad index")
        check_identity(equations(reps[i], True), doc)
    else:
        require(len(doc["probes"]) == len(reps), "incomplete coverage")
        for labels, record in zip(reps, doc["probes"]):
            check_probe(labels, record)


def rejected(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise ValueError("negative control unexpectedly passed")


def certificate_tests(reps):
    # c = Re[(cos(theta)+i sin(theta))^12] when theta=2pi/13.
    # q(t) = sin(13 theta)/sin(theta), t=sin(theta).
    def trig(n, parity):
        out = [0]*13
        for i in range(parity, n+1, 2):
            k = (n-i)//2
            for j in range(k+1):
                out[i-parity+2*j] += choose(n, i)*(-1)**(i//2+j)*choose(k, j)
        return out
    good = dict(q=trig(13, 1), interval=["46472/100000", "46473/100000"],
                values=[trig(12, 0), [0, 1], [1]] + [[] for _ in range(25)])
    check_probe(tuple((i, 0) for i in range(6)), good)
    rejected(check_probe, SIX, good)
    rejected(check_probe, SIX, dict(good, interval=[0, "1/10"]))
    # Generic identity checker on 1+x^2=0, which has no real root.
    toy = [add(const(1), {(0, 0): Q(1)})]
    valid = dict(multipliers=[[[-1, []]]], squares=[[1, [[1, [0]]]]])
    check_identity(toy, valid)
    rejected(check_identity, toy, dict(valid, squares=[]))
    rejected(check_identity, toy, dict(valid, squares=[[-1, [[1, [0]]]]]))
    rejected(check_answer, reps, dict(f=6, index=0, multipliers=[[]]*35, squares=[]))
    rejected(check_answer, reps, dict(f=7, probes=[good]*59))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--list", action="store_true")
    mode.add_argument("--check", metavar="FILE")
    args = parser.parse_args()
    check_lower()
    require(upper_test(EIGHT, 1), "published construction")
    require(rows(EIGHT)[:3] == (ALL-{0, 1, 12}, ALL-{0}, {0}), "published rows")
    require(upper_test(SEVEN, 6), "seven-state construction")
    require(rows(SEVEN)[:3] == (ALL-{0, 6, 7}, ALL-{0}, {0, 1, 11}), "wrong rows")
    reps = classify()
    if args.list:
        print(json.dumps(reps, separators=(",", ":")))
        return
    if args.check:
        with open(args.check, encoding="utf-8") as f:
            doc = json.load(f)
        check_answer(reps, doc)
        print("PASS certificate for f_GBS(13) =", doc["f"])
        return
    print("PASS 14 directions, 168 nonidentity shifts, 2352 exact line-probe tests")
    print("PASS Fourier orthogonality and Weyl twirl. C(5,2) = 10 < 14, so f >= 6")
    print("PASS Yuan et al. size 8 at d = 13, r = 1")
    print("PASS size 7 at d = 13, r = 6. D_0, D_1, D_2:")
    for i, row in enumerate(rows(SEVEN)[:3]):
        print("  D_%d =" % i, sorted(row))
    print("PASS each upper test: 286 exact minors, 8192 support masks, shift-2 obstruction")
    print("PASS 29581203652 six-sets, 4491960 normalized frames, 5040 with all directions (840 per area)")
    print("PASS 60 orbits (24 stabilizers of size 1, 36 of size 2), covering 31004064 sets")
    print("PASS first representative:", reps[0])
    for sublabels in combinations(SEVEN, 6):
        require(clean(sublabels) and not upper_test(sublabels, 6), "deletion control")
        k = min(clean(sublabels))
        require(all(probe_zero(k, v) for v in differences(sublabels)), "deletion probe")
    require(not upper_test(SEVEN, 1) and not upper_test(SIX, 6), "insufficient rows")
    rejected(differences, SEVEN[:-1]+(ZERO,))
    print("PASS 7 distinguishable deletions. Controls reject wrong frequency, duplicate and insufficient rows")
    certificate_tests(reps)
    print("PASS algebraic probe and polynomial identity fixtures; 6 invalid certificates rejected")
    print("VERIFIED 6 <= f_GBS(13) <= 7. No claim that the six-state question is settled.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, TypeError, KeyError, IndexError, OSError, ZeroDivisionError) as exc:
        sys.exit("FAIL: "+str(exc))
