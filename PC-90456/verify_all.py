#!/usr/bin/env python3
"""Exact, deterministic checks for PC-90456. Run python3 -B verify_all.py."""
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Refusing optimized Python (-O or -OO).")


def check(ok, description):
    if not ok:
        raise ValueError(description)


def negative(label, test):
    try:
        test()
    except ValueError as exc:
        print("Negative control rejected:", label, "-", exc)
    else:
        raise RuntimeError("negative control passed unexpectedly: " + label)


A = Q(1, 4)
WEIGHTS = (3, 3, 3, 2, 2, 1, 1, 1)
U = tuple(6 * Q(3, 5)**i for i in range(9))
LABELS = tuple(j for j, w in enumerate(WEIGHTS) for _ in range(w))
ANSWERS = tuple((1 - A) * u for u in U[:-1])


def polynomial(x):
    return x - x*x/6 - Q(1, 10)


def certificate(weights):
    check(sum(weights) == 16 and len(weights) == 8, "label partition")
    check(0 < U[8] < 3 < U[0] and polynomial(U[8]) < 0 and
          polynomial(U[0]) < 0, "outside the bins")
    for j, w in enumerate(weights):
        c = ANSWERS[j]
        check((c/(1+A), c/(1-A)) == (U[j+1], U[j]), "interval endpoints")
        peak = max(U[j+1], min(Q(3), U[j]))
        check(polynomial(peak) * Q(15, 112) <= Q(w, 16),
              "insufficient weight in bin %d" % j)
    lower = Q(15, 112) * (1 - Q(3, 6) - Q(1, 10))
    check(lower == Q(3, 56) > Q(1, 24), "canonical threshold")


# Polynomials are sets of monomial bit masks with XOR as addition.
def bits(mask):
    while mask:
        low = mask & -mask
        yield low
        mask ^= low


def mons(n, deg):
    return [sum(1 << i for i in inds) for inds in combinations(range(n), deg)]


def span(rows):
    values = [0]
    for row in rows:
        values += [x ^ row for x in values]
    return values


def independent(rows):
    pivots = {}
    indices = []
    for i, row in enumerate(rows):
        while row:
            bit = row & -row
            if bit not in pivots:
                pivots[bit] = row
                indices.append(i)
                break
            row ^= pivots[bit]
    return indices


def translation_rows(n, cubic):
    return [sum(m ^ p for m in cubic if (m & p) == p) for p in mons(n, 2)]


def complement_and_kernel(n, rows):
    # Row echelon form, pivoting on the least significant remaining bit.
    echelon = {}
    for row in rows:
        for pivot in sorted(echelon):
            if row & pivot:
                row ^= echelon[pivot]
        if row:
            echelon[row & -row] = row
    pivot_bits = sorted(echelon)
    basis = pivot_bits.copy()
    for free in mons(n, 1):
        if free in echelon:
            continue
        x = free
        for pivot in reversed(pivot_bits):
            if bin(x & echelon[pivot]).count("1") % 2:
                x |= pivot
        basis.append(x)
    return basis


def multiply(left, right):
    out = set()
    for u in left:
        for v in right:
            out ^= {u | v}
    return out


def substitute(poly, forms):
    result = set()
    for m in poly:
        term = {0}
        for b in bits(m):
            term = multiply(term, forms[b])
        result ^= term
    return result


def quadratic_gap(poly, free):
    factor = 1
    while True:
        pair = next((m for m in poly if m & (m-1)), None)
        if pair is None:
            if poly - {0}:
                return 0
            return (-1 if 0 in poly else 1) * (factor << free)
        y = pair & -pair
        z = pair ^ y
        check(z & (z-1) == 0, "nonquadratic residual")
        rem = poly - {pair}
        left = {m ^ y for m in rem if m & y}
        right = {m ^ z for m in rem if m & z}
        poly = {m for m in rem if not (m & pair)} ^ multiply(left, right)
        factor *= 2
        free -= 2


def exact_branch(poly, rank, new_basis):
    n = len(new_basis)
    forms = {b: {1 << i for i, v in enumerate(new_basis) if b & v}
             for b in mons(n, 1)}
    changed = substitute(poly, forms)
    low = (1 << rank) - 1
    result = 0
    for fixed in range(1 << rank):
        sliced = set()
        for m in changed:
            if m & low & ~fixed == 0:
                sliced ^= {m & ~low}
        result += quadratic_gap(sliced, n-rank)
    return result


def estimator_for_cubic(n, cubic):
    """Precompute the public choice of rows, or a change of coordinates."""
    rows = translation_rows(n, cubic)
    selected = independent(rows)
    rank = len(selected)
    if rank < 4:
        basis = complement_and_kernel(n, rows)

        def predict(poly):
            return Q(exact_branch(poly, rank, basis)**2, 1 << (2*n))
    else:
        pairs = mons(n, 2)
        masks = [pairs[i] for i in selected[:4]]

        def predict(poly):
            label = sum((mask in poly) << b for b, mask in enumerate(masks))
            return ANSWERS[LABELS[label]] / (1 << n)
    return predict


def estimate(n, monomials):
    """Polynomial-time estimate of ngap squared. Supply a set of bit masks."""
    poly = set(monomials)
    check(n >= 3 and all(0 < m < (1 << n) and bin(m).count("1") <= 3
                         for m in poly), "invalid multilinear input")
    cubic = {m for m in poly if bin(m).count("1") == 3}
    return estimator_for_cubic(n, cubic)(poly)


def truth(n, poly):
    return sum((sum(x & m == m for m in poly) % 2) << x
               for x in range(1 << n))


def direct_gap(n, table):
    return (1 << n) - 2*bin(table).count("1")


def success(c, x):
    return abs(c-x) <= A*x


def check_cubic(n, cubic):
    N = 1 << n
    lower = mons(n, 1) + mons(n, 2)
    rows = translation_rows(n, cubic)
    selected = independent(rows)
    r = len(selected)
    predict = estimator_for_cubic(n, cubic)
    check(predict(cubic) == estimate(n, cubic), "estimator entry point")
    if r < 4:
        basis = complement_and_kernel(n, rows)
        check(len(basis) == n and len(independent(basis)) == n, "full basis")
        kernel = [x for x in range(N)
                  if all(bin(x & row).count("1") % 2 == 0 for row in rows)]
        check(sorted(span(basis[r:])) == kernel, "kernel basis")
    total = 1 << len(lower)
    table = truth(n, cubic)
    mon_tables = [truth(n, {m}) for m in lower]
    poly = set(cubic)
    histogram = defaultdict(Counter)
    s1 = s2 = hits = 0
    for i in range(total):
        if i:
            # Gray-code enumeration, toggling one lower coefficient.
            pos = (i & -i).bit_length()-1
            poly ^= {lower[pos]}
            table ^= mon_tables[pos]
        gap = direct_gap(n, table)
        square = gap*gap
        s1 += square
        s2 += square*square
        if r < 4:
            predicted = exact_branch(poly, r, basis)
            check(predicted == gap, "wrong signed gap on exact branch")
            c = Q(predicted**2, N)
        else:
            label = sum((lower[n+j] in poly) << b
                        for b, j in enumerate(selected[:4]))
            histogram[square][label] += 1
            c = ANSWERS[LABELS[label]]
        output = predict(poly)
        check(output*N == c, "estimator implementation")
        hits += success(output, Q(square, N*N))
    check(s1 == total*N and s2 == total*(3*N*N-2*N), "conditional moments")
    for counts in histogram.values():
        check(len(counts) == 16 and len(set(counts.values())) == 1,
              "label independence on a squared-gap level set")
    check(Q(hits, total) >= Q(15, 112)*(Q(2, 5)+Q(1, 3*N)), "finite bound")
    return r, hits, total


def check_estimators():
    for n in (3, 4):
        cubics = mons(n, 3)
        results = [check_cubic(n, {cubics[b.bit_length()-1] for b in bits(mask)})
                   for mask in range(1 << len(cubics))]
        print("All n=%d inputs: %d/%d successes in %d cubic strata" %
              (n, sum(x[1] for x in results), sum(x[2] for x in results),
               len(results)))
    for cubic, target in (({7, 11, 19}, 3), ({7, 25}, 5)):
        r, hits, total = check_cubic(5, cubic)
        check(r == target, "test did not exercise intended rank")
        print("Fixed n=5 cubic masks %s, rank %d: %d/%d successes" %
              (sorted(cubic), r, hits, total))
    check(not success(Q(1), Q(0)) and success(Q(0), Q(0)), "zero convention")
    negative("fixed positive answer on the zero target",
             lambda: check(success(Q(1), Q(0)), "nonzero error at X=0"))


def identities():
    # At n=3, degree <=3 gives all sign tables pinned positive at zero.
    # A weighted even moment with four slots equals the three pairings
    # minus twice the all-equal contribution.
    n = 3
    N = 1 << n
    forms = [truth(n, {i}) for i in range(1, N)]
    tables = span(forms)
    check(sorted(tables) == list(range(0, 1 << N, 2)), "uniform truth tables")
    vectors = [[1 if (h >> x) & 1 == 0 else -1 for x in range(N)]
               for h in (0, forms[0], forms[-1], forms[1] ^ forms[3])]
    vectors.append([int(x % 3 == 0) for x in range(N)])
    dots = [[sum(a*b for a, b in zip(u, v)) for v in vectors] for u in vectors]
    samples = [[sum(t*(-1 if (table >> x) & 1 else 1)
                    for x, t in enumerate(v)) for v in vectors] for table in tables]
    for i, j, k, l in product(range(len(vectors)), repeat=4):
        wick = (dots[i][j]*dots[k][l] + dots[i][k]*dots[j][l]
                + dots[i][l]*dots[j][k])
        correction = 2 * sum(vectors[i][x]*vectors[j][x]*vectors[k][x]*vectors[l][x]
                             for x in range(N))
        measured = sum(v[i]*v[j]*v[k]*v[l] for v in samples)
        check(measured == len(samples)*(wick-correction), "mixed moment")
    print("Weighted fourth moments: 625 exact identities")

    n = 6
    N = 1 << n
    for masks in ([1, 2, 4], [7, 56], [1, 3, 5, 9, 17, 33]):
        generators = [truth(n, {m}) for m in masks]
        shifts = span(generators)
        fibers = Counter(tuple((h >> x) & 1 for h in generators) for x in range(N))
        for cutoff in (4, 8, N+1):
            outside = [x for x in range(N)
                       if fibers[tuple((h >> x) & 1 for h in generators)] < cutoff]
            squares = sum(sum(1-2*((h >> x) & 1) for x in outside)**2
                          for h in shifts)
            check(squares == len(shifts)*sum(v*v for v in fibers.values() if v < cutoff),
                  "residual covariance identity")
        if masks == [7, 56]:
            for mask, h in enumerate(shifts):
                check(Q(direct_gap(n, h), N) == Q(3, 4)**bin(mask).count("1"),
                      "matching covariance")
        if masks[0] == 1 and len(masks) == 6:
            check(sorted(fibers.values()) == [1]*32 + [32], "subcube fibers")
    print("Covariance: 9 fiber identities, matching and subcube examples passed")


# Interval arithmetic. All power series have alternating decreasing terms on
# the ranges used here, except log, whose tail is bounded by a geometric sum.
def sqrt_bound(x):
    check(x > 0, "positive square root input")
    scale = 10**30
    lo = isqrt(x.numerator*scale**2 // x.denominator)
    return Q(lo, scale), Q(lo+1, scale)


def brackets(terms):
    s = sum(terms[:-1], Q(0))
    t = s + terms[-1]
    return min(s, t), max(s, t)


def arctan_inv(m):
    return brackets([Q((-1)**k, (2*k+1)*m**(2*k+1)) for k in range(25)])


def pi_bounds():
    # Machin identity: tan(4 atan(1/5)) = 120/119. Subtract atan(1/239).
    u = Q(1, 5)
    u = 2*u/(1-u*u)
    u = 2*u/(1-u*u)
    check((u-Q(1,239))/(1+u*Q(1,239)) == 1, "Machin identity")
    a, b = arctan_inv(5)
    c, d = arctan_inv(239)
    return 16*a-4*d, 16*b-4*c


PI_LO, PI_HI = pi_bounds()
C_LO = sqrt_bound(2/PI_HI)[0]
C_HI = sqrt_bound(2/PI_LO)[1]


def normal_mass(t, moment=0):
    # sqrt(2/pi) * integral_0^t u^moment exp(-u^2/2) du
    check(0 <= t and t*t <= 2 and moment in (0, 2), "alternating series domain")
    lo, hi = brackets([(-1)**k*t**(2*k+1+moment) /
                       (2**k*factorial(k)*(2*k+1+moment)) for k in range(25)])
    return C_LO*lo, C_HI*hi


def interval_mass(lo, hi):
    l = sqrt_bound(lo/(1+A))[0]
    r = sqrt_bound(hi/(1-A))[1]
    lower = normal_mass(sqrt_bound(lo/(1-A))[0])[0] - normal_mass(
        sqrt_bound(hi/(1+A))[1])[1]
    return lower, normal_mass(r)[1] - normal_mass(l)[0]


def enclose(name, pair, left, right):
    check(Q(left) < pair[0] <= pair[1] < Q(right), name + " enclosure")
    print(name + " in (" + left + ", " + right + ")")


def numerical_certificates():
    # log((1+a)/(1-a)) = 2 atanh(a)
    count = 20
    log_lo = 2*sum(A**(2*k+1)/(2*k+1) for k in range(count))
    log_hi = log_lo+2*A**(2*count+1)/((2*count+1)*(1-A*A))
    factor = (1-A*A)/(2*A)
    c = factor*log_lo, factor*log_hi
    enclose("Optimal scale at a=1/4", c, "0.95779804", "0.95779805")
    enclose("B(1/4)", interval_mass(*c), "0.12293760", "0.12293761")
    plain = interval_mass(Q(1), Q(1))
    enclose("Unit-scale limiting success", plain, "0.12288029", "0.12288030")
    check(plain[0] > Q(1, 24), "unit-scale limiting success threshold")
    left, right = Q("0.436039255"), Q("0.436039256")
    check(normal_mass(left, 2)[1] < Q(1, 192)/A < normal_mass(right, 2)[0],
          "sampler-budget root")
    sampler = 1-normal_mass(right)[1], 1-normal_mass(left)[0]
    enclose("Sampler transfer at l1=1/192", sampler, "0.66280824", "0.66280826")
    negative("overstated unit-scale success",
             lambda: check(plain[1] >= Q(1, 8), "strictly below 1/8"))



def query_checks():
    # Every labeled graph on six vertices. The indicator of a vertex set
    # belongs to S_0 precisely if it is independent in the graph of pairs.
    n = 6
    N = 1 << n
    pairs = mons(n, 2)
    truth_pair = [truth(n, {m}) for m in pairs]
    for graph in range(1 << len(pairs)):
        covered = 0
        for b in bits(graph):
            covered |= truth_pair[b.bit_length()-1]
        ell = bin(graph).count("1")
        check(Q(N-bin(covered).count("1"), N) <= Q(1, 2)+Q(1, 2**(ell+1)),
              "pair-center inequality")
    print("Pair-center bound: 32768 labeled graphs on 6 vertices")

    def dimension(n):
        return sum(len(mons(n, d)) for d in (1, 2, 3))

    cases = 0
    for n in range(3, 9):
        all_mons = sum((mons(n, d) for d in (1, 2, 3)), [])
        for k in range(n):
            for ell in range(n-k):
                if k+ell == 0:
                    continue
                centers = [1 << i for i in range(k)] + [
                    (1 << k) | (1 << (k+i+1)) for i in range(ell)]
                missing = [m for m in all_mons if any(m & c == c for c in centers)]
                expected = (dimension(n)-dimension(n-k)
                            + ell*(n-k-1)-ell*(ell-1)//2)
                check(len(missing) == expected, "missing dimension")
                sizes = Counter(sum(1 << i for i, m in enumerate(missing)
                                    if x & m == m) for x in range(1 << n))
                check(Q(sizes.pop(0), 1 << n) == Q(1, 1 << k)*(
                    Q(1, 2)+Q(1, 2**(ell+1))), "large fiber size")
                check(set(sizes.values()) == {1}, "other fibers are singletons")
                cases += 1
    print("Matching constructions: %d dimension and fiber checks" % cases)

    # Empty center, intersecting pairs, singleton and pair together.
    examples = [
        [(0, (7, 56))],
        [(3, (8, 16)), (5, (32, 64))],
        [(1, (24, 96)), (6, (128, 256))],
    ]
    for collection in examples:
        r = len(collection[0][1])
        monomials = [c | v for c, tails in collection for v in tails]
        n = max(monomials).bit_length()
        outside = [x for x in range(1 << n)
                   if any(x & c == c for c, _ in collection)]
        shifts = span([truth(n, {m}) for m in monomials])
        covs = [Q(sum(1-2*((h >> x) & 1) for x in outside), 1 << n)
                for h in shifts]
        check(min(covs) >= 0 and sum(map(abs, covs))/len(covs) <= Q(7, 8)**r,
              "adaptive residual covariance bound")
    print("Adaptive residual covariance: 3 disjoint-remainder examples passed")


def cube_and_grid_checks():
    # Exhaust all 7-bit coefficient vectors. Compute the cube integral of X-1
    # and compare it with the largest correlation with linear signs.
    n = 3
    N = 1 << n
    tables = span([truth(n, {m}) for m in range(1, 8)])
    values = [direct_gap(n, t)**2-N for t in tables]
    order = len(values)
    largest = max(abs(sum(v*(-1)**bin(i & u).count("1")
                          for i, v in enumerate(values))) for u in range(order))
    # Sum over the first shift and factor the other two averages.
    rhs = sum(sum(v * values[i ^ h] for i, v in enumerate(values))**2
              for h in range(order))
    check(largest**4 <= order*rhs, "two-dimensional cube inequality")
    print("Cube inequality: all 128 linear signs on n=3 coefficients")

    # Worst-case endpoint. For each possible count, include every grid
    # point that can minimize the perturbed squared distance, ties included.
    for err, grid in ((Q(1, 4), 6), (Q(9, 10), 18), (Q(99, 100), 57)):
        check(grid*grid*(1-err) > 16*(1+err), "refinement grid size")
        for width in range(1, 101):
            step = max(1, width//grid)
            trials = list(range(0, width, step))+[width]
            for target in range(width+1):
                best = min((t-target)**2 for t in trials)
                for t in trials:
                    if (err.denominator-err.numerator)*(t-target)**2 <= (
                            err.denominator+err.numerator)*best:
                        check(4*abs(target-t) < width,
                              "possible perturbed minimizer out of range")
    print("Worst-case refinement: widths 1..100, three error bounds")


def main():
    certificate(WEIGHTS)
    print("Finite certificate: 8 intervals, 16 labels, 3/56 > 1/24")
    negative("one label moved from bin 1 to bin 7",
             lambda: certificate((3, 2, 3, 2, 2, 1, 1, 2)))
    check_estimators()
    identities()
    query_checks()
    cube_and_grid_checks()
    numerical_certificates()
    print("PASS: all exact checks and all 3 negative controls")


if __name__ == "__main__":
    main()
