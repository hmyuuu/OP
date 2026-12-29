"""Exact finite checks for PC-14430. No network, files, randomness or workers."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod


def require(condition, name):
    if not condition:
        raise AssertionError(name)


def same(left, right, name):
    require(left == right, name)


def det(a):
    # Recursive Laplace expansion, including the empty determinant.
    if not a:
        return 1
    return sum((-1)**j * x * det(tuple(row[:j] + row[j+1:] for row in a[1:]))
               for j, x in enumerate(a[0]) if x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def gram(a):
    return tuple(tuple(dot(x, y) for y in a) for x in a)


def sub(p, ids):
    return tuple(tuple(p[i][j] for j in ids) for i in ids)


def drop(a, ids):
    return tuple(tuple(x for i, x in enumerate(row) if i not in ids) for row in a)


def matvec(a, x):
    return tuple(dot(row, x) for row in a)


def projection(a, n):
    # Build each bilinear entry from a bordered Gram determinant.
    g = gram(a)
    v = det(g)
    cols = [tuple(row[i] for row in a) for i in range(n)]

    def entry(i, j):
        bordered = tuple(row+(c,) for row, c in zip(g, cols[j]))
        return Q(det(bordered + (cols[i]+(int(i == j),),)), v)
    return tuple(tuple(entry(i, j) for j in range(n)) for i in range(n))


def diag(p):
    return tuple(row[i] for i, row in enumerate(p))


def leverage(p):
    return dot(diag(p), diag(p))


def check_projection(p, r):
    same(sum(diag(p)), r, "trace")
    for i, row in enumerate(p):
        for j, col in enumerate(p):
            same(row[j], col[i], "symmetry")
            same(dot(row, col), row[j], "idempotence")


def pivot(p, i):
    return tuple(tuple(p[a][b] - p[a][i]*p[i][b]/p[i][i]
                       for b in range(len(p))) for a in range(len(p)))


def g(r, k):
    return prod(r + 2*j for j in range(k))


def gaussian(n, m, k):
    return prod(g(r, k) for r in range(n-m+1, n+1))


def double_odd(c):
    return prod(range(1, 2*c, 2))


def occupancy_weight(counts):
    return Q(1, prod(double_odd(c) for c in counts))


def multi_counts(n, k):
    for seq in combinations_with_replacement(range(n), k):
        counts = tuple(seq.count(i) for i in range(n))
        ways = factorial(k) // prod(factorial(c) for c in counts)
        yield seq, counts, ways


def spherical_average(p, r, k):
    # Gaussian pairing recursion for E product(theta_i^(2c_i)).
    @lru_cache(None)
    def wick(indices):
        if not indices:
            return Q(1)
        return sum(p[indices[0]][indices[j]] *
                   wick(indices[1:j]+indices[j+1:])
                   for j in range(1, len(indices)))

    total = Q()
    for seq, counts, ways in multi_counts(len(p), k):
        indices = tuple(i for i in seq for _ in range(2))
        total += ways * occupancy_weight(counts) * wick(indices)
    same(sum(wick((i,)*4) for i in range(len(p))), 3*leverage(p),
         "spherical fourth powers")
    return total / g(r, k)


def verify_pivots(p, r, s, ids):
    expected = det(sub(p, ids))
    for order in (ids, ids[::-1]):
        q, value = p, Q(1)
        for step, i in enumerate(order):
            value *= q[i][i]
            if not value:
                break
            nxt = pivot(q, i)
            check_projection(nxt, r-step-1)
            require(0 <= leverage(q)-leverage(nxt) <= 2, "pivot cost")
            q = nxt
        same(value, expected, "principal pivot product")
    return expected


def normalized(n, m):
    # Row and column sign switches give equal-size orbits of size 2^(n+m-1).
    if m == 0:
        yield ()
        return
    choices = [(1,)+row for row in product((-1, 1), repeat=n-1)]
    for rows in product(choices, repeat=m-1):
        yield ((1,)*n,) + rows


def check_moments():
    z = {}
    matrices = projections = deletions = comparisons = 0
    for n in range(1, 5):
        cube = tuple(product((-1, 1), repeat=n))
        for m in range(n+1):
            r = n-m
            count = 0
            ks = range(1, 5)
            raw = Counter()
            step = Counter()
            square = Counter()
            deleted = Counter()
            for a in normalized(n, m):
                matrices += 1
                count += 1
                v = det(gram(a))
                if not v:
                    continue
                for k in ks:
                    raw[k] += v**k
                if not r:
                    continue
                p = projection(a, n)
                projections += 1
                check_projection(p, r)
                for row in a:
                    same(matvec(p, row), (0,)*n, "kernel")
                heights = []
                for x in cube:
                    h = dot(x, matvec(p, x))
                    same(v*h, det(gram(a+(x,))), "row extension")
                    heights.append(h)
                for k in ks:
                    moment = sum(h**k for h in heights)/len(cube)
                    ratio = moment/g(r, k)
                    same(ratio, spherical_average(p, r, k), "spherical occupancy")
                    require(r**k <= moment <= g(r, k), "row moment bounds")
                    loss = 3*comb(k, 2)*leverage(p)/(r*(r+2))
                    require(ratio**loss.denominator * 3**loss.numerator >= 1,
                            "pair bound (10)")
                    step[k] += v**k * moment
                    square[k] += v**k * leverage(p)
                for s in range(1, r+1):
                    values = []
                    for ids in combinations(range(n), s):
                        minor = verify_pivots(p, r, s, ids)
                        same(v*minor, det(gram(drop(a, ids))), "column deletion")
                        values.append(minor)
                        deletions += 1
                    for k in ks:
                        total = sum(x**k for x in values)
                        deleted[s, k] += v**k * total
                        if k >= 2:
                            lhs = (factorial(s)*total)**2 * n**(s*(k-2))
                            rhs = max(0, leverage(p)-2*s)**(s*k)
                            require(lhs >= rhs, "ordered pivot lower bound")
            same(count, 2**((n-1)*max(0, m-1)), "orbit count")
            for k in ks:
                z[n, m, k] = Q(raw[k], count)
                require(0 < z[n, m, k] <= gaussian(n, m, k), "Gaussian majorant")
                if m:
                    same(z[n, m, k], prior[k], "weighted prefix recurrence")
                if m == n:
                    same(gaussian(n, n, k),
                         factorial(n)**k * prod(comb(n+2*j, 2*j) for j in range(k)),
                         "binomial identity (19)")
                    if k == 1:
                        same(z[n, n, k], factorial(n), "second moment")
                for s in range(1, r+1):
                    smaller = z[n-s, m, k] if n > s else Q(1)
                    same(deleted[s, k]/(count*comb(n, s)), smaller,
                         "weighted deletion identity")
                    if k >= 2:
                        exp_diff = gaussian(n, m, k)*smaller / (
                            gaussian(n-s, m, k)*z[n, m, k])
                        lhs = n*max(0, square[k]/raw[k]-2*s)/(r+2*k)**2
                        require(lhs**(s*k) <= exp_diff**2, "deletion bound (8)")
                        comparisons += 1
            prior = {k: Q(step[k], count) for k in ks}
    same(z[4, 4, 2], 2112, "fourth moment n=4")
    print(f"PASS  {matrices} sign representatives, {projections} kernel projections")
    print(f"PASS  {deletions} principal deletions, {comparisons} weighted bounds")
    print("PASS  row moments through order 8, spherical pairings, (7)-(10), (19)")


def check_draws():
    cases = 0
    for weights in ((1,)*9, (2,)*8+(1,)*4, (1, 2, 3, 4), (3, 4, 5, 7, 8)):
        q = tuple(Q(w, sum(weights)) for w in weights)
        n = len(q)
        prev = None
        for j in range(6):
            total, penalty = Q(), Q()
            marked = [Q() for _ in q]
            reverse = [Q() for _ in q]
            for seq, counts, ways in multi_counts(n, j):
                prob = ways*prod((q[i] for i in seq), start=Q(1))
                mass = prob*occupancy_weight(counts)
                total += mass
                for i, c in enumerate(counts):
                    marked[i] += c*mass
                    reverse[i] += mass/(2*c+1)
                    penalty += mass*q[i]*(2*c)/(2*c+1)
            if prev is not None:
                same(total, prev-old_penalty, "insertion recurrence (12)")
                for i in range(n):
                    same(marked[i], j*q[i]*old_reverse[i], "marked draw")
            if sum(sorted(q, reverse=True)[:j+1]) <= Q(1, 2):
                b = penalty/total
                upper = Q(4*j, 3)*dot(q, q)
                lower = Q(2*j, 3)*sum(t*t*(1-2*j*t) for t in q)
                require(lower <= b <= min(Q(1, 2), upper), "draw bounds (13)")
                cases += 1
            prev, old_reverse, old_penalty = total, reverse, penalty
    require(cases >= 8, "constrained insertion cases")
    print(f"PASS  weighted draws, 24 insertion identities, {cases} two-sided bounds")

def cofactor(a, i):
    b = a[:i]+a[i+1:]
    return tuple((-1)**(i+j)*det(drop(b, (j,))) for j in range(len(a)))


def check_rows():
    n = 4
    cube = tuple(product((-1, 1), repeat=n))
    pairs = independent = 0
    for a in normalized(n, n):
        d = det(a)
        if not d:
            continue
        independent += 1
        normals = [cofactor(a, i) for i in range(n)]
        for i, z in enumerate(normals):
            same(matvec(a, z), tuple(d*int(j == i) for j in range(n)),
                 "column of adjugate")
            base = a[:i]+a[i+1:]
            counts = Counter()
            for x in cube:
                val = det(a[:i]+(x,)+a[i+1:])
                same(val, dot(x, z), "off-row linear form")
                require(val*val <= n*det(gram(base)), "last height")
                counts[val] += 1
            for s in range(1, n+1):
                for ids in combinations(range(n), s):
                    restricted = tuple(z[j] for j in ids)
                    freqs = Counter(dot(t, restricted)
                                    for t in product((-1, 1), repeat=s))
                    require(max(counts.values()) <= max(freqs.values())*2**(n-s),
                            "restriction concentration")
        for t in range(1, n+1):
            zeros = sum(all(dot(x, z) == 0 for z in normals[:t]) for x in cube)
            require(zeros <= 2**(n-t), "independent lines and cube")
            pairs += 1
    same(independent, 174, "normalized nonsingular matrices")
    # All 5 x 5 orbits via 4 x 4 binary determinants after sign normalization.
    four = tuple(product((0, 1), repeat=4))
    hist = Counter(16*abs(det(rows)) for rows in product(four, repeat=4))
    same(sum(hist.values()), 2**16, "order five orbits")
    same(sum(d*d*b for d, b in hist.items()), 2**16*factorial(5),
         "order five second moment")
    same(set(hist), {0, 16, 32, 48}, "order five support")
    print(f"PASS  {independent} full-rank orbits at n=4, {pairs} cube bounds")
    print("PASS  n=5 absolute determinant counts " +
          " ".join(f"{d}={hist[d]}" for d in sorted(hist)))


def log_bounds(x, terms=18):
    # log x = 2 atanh((x-1)/(x+1)), geometric majorant on the remainder.
    x = Q(x)
    require(x > 0, "log domain")
    if x < 1:
        lo, hi = log_bounds(1/x, terms)
        return -hi, -lo
    t = (x-1)/(x+1)
    lo = 2*sum(t**(2*j+1)/(2*j+1) for j in range(terms))
    return lo, lo + 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))


def transition(correction):
    # The Gaussian constant 3/2 in the log moment drops by correction.
    lo, hi = log_bounds(2)
    a = (Q(3, 2)-correction)/2
    b_lo, b_hi = a-hi/2, a-lo/2
    require(-Q(97, 1000) < b_lo < b_hi < -Q(96, 1000), "shift interval")
    return b_lo, b_hi


def check_thresholds():
    lo, hi = log_bounds(2)
    c, d = log_bounds(Q(11, 16))
    require(Q(693147, 10**6) < lo < hi < Q(693148, 10**6), "log two")
    require(-Q(375, 1000) < c < d < -Q(374, 1000), "log ratio")
    require(Q(3, 2) + c > 0, "convexity")
    for h in (Q(8, 9), Q(1)):
        upper = 3*hi/64+h*h*(Q(3, 2)+d)-2*h*lo
        require(upper < -Q(1, 5), "finite tail endpoint")
    require(3*lo > Q(1, 2), "decreasing log(w)/w^2")
    # Independent integer test of the exact Markov expression at square n.
    # (4/5)^n is even smaller than exp(-n/5).
    for w in (8, 9, 10, 16, 19, 32, 48, 64):
        n = w*w
        numerator = prod(comb(n+2*j, 2*j) for j in range(w))
        require(numerator*(5*w)**n < (2*w)**(2*n)*4**n, "exact finite tail")
    require(256**256 >= factorial(256)*32**32, "attainability at 256")
    # Expand the normalized objective at q = t/sqrt(n) = 1 + z/L.
    # Its L^0 term is 2b + log(2) - 1/2 and its L^-1 term is
    # 2z(b+log(2)) - z^2/2. Check cancellation and strict gain
    # directly by interval bounds for the unexpanded expression as well.
    b_lo, b_hi = transition(1)
    for L in (16, 32, 64, 128, 512, 1024, 4096):
        q = 1+(Q(1, 2)+lo)/L
        logq, logq_hi = log_bounds(q)
        objective_lo = 2*q*(Q(L, 2)+b_lo)-q*q*(Q(L, 2)-lo-logq+Q(1, 2))
        objective_hi = 2*q*(Q(L, 2)+b_hi)-q*q*(Q(L, 2)-hi-logq_hi+Q(1, 2))
        require(Q(2, 3) < L*(objective_lo-Q(L, 2)) <=
                L*(objective_hi-Q(L, 2)) < Q(9, 10), "critical gain interval")
    print("PASS  rational log bounds, finite tail for n>=64, 8 exact Markov tests")
    print("PASS  attainable at n=256, -0.097 < b_* < -0.096, 7 saddle checks")


def controls():
    # Each intentionally false assertion must actually raise the named failure.
    # No success on unrelated exceptions.
    a = ((1, 1, 1, 1), (1, 1, -1, -1))
    p = projection(a, 4)
    v = det(gram(a))
    q = pivot(p, 0)
    h = ((1, 1, 1, 1), (1, -1, 1, -1),
         (1, 1, -1, -1), (1, -1, -1, 1))
    bad_z = list(cofactor(h, 0))
    bad_z[1] *= -1
    wrong = [
        ("wrong kernel rank", lambda: check_projection(p, 3), "trace"),
        ("omitted deletion factor",
         lambda: same(det(gram(drop(a, (0,)))), v, "column deletion"),
         "column deletion"),
        ("independent pivots",
         lambda: same(p[0][0]*p[1][1], p[0][0]*q[1][1], "principal pivot product"),
         "principal pivot product"),
        ("unpenalized double draw",
         lambda: same(occupancy_weight((2, 0)), 1, "double draw"), "double draw"),
        ("changed Gaussian spacing",
         lambda: same(gaussian(5, 4, 3), prod(r+j for r in range(2, 6)
                                             for j in range(3)), "spacing"),
         "spacing"),
        ("flipped cofactor",
         lambda: same(matvec(h, bad_z), (det(h), 0, 0, 0), "column of adjugate"),
         "column of adjugate"),
        ("missing sign correction", lambda: transition(0), "shift interval"),
        ("incorrect finite margin",
         lambda: require(3*log_bounds(2)[0]/64+Q(3, 2)+log_bounds(Q(11,16))[0]
                         -2*log_bounds(2)[1] <= -Q(1, 4), "finite tail endpoint"),
         "finite tail endpoint"),
    ]
    for label, test, expected in wrong:
        try:
            test()
        except AssertionError as exc:
            same(str(exc), expected, "unexpected failure")
            print("REJECT  " + label)
        else:
            raise AssertionError("negative control passed: " + label)
    print(f"PASS  {len(wrong)} negative controls rejected as expected")


if __name__ == "__main__":
    print("PC-14430 | finite verification | integer and rational arithmetic")
    check_moments()
    check_draws()
    check_rows()
    check_thresholds()
    controls()
    print("PASS  all finite checks completed")
