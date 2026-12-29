"""Exact finite checks for PC-7271. Python standard library only, no input."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def rank(rows, p):
    pivots = {}
    for row in rows:
        v = [x % p for x in row]
        for j in range(len(v)):
            a = v[j]
            if not a:
                continue
            if j not in pivots:
                inv = pow(a, -1, p)
                pivots[j] = [x * inv % p for x in v]
                break
            v = [(x - a * y) % p for x, y in zip(v, pivots[j])]
    return len(pivots)


def mds(B, p):
    n = len(B[0])
    return (prime(p) and len(B) >= n > 0 and all(len(b) == n for b in B)
            and all(rank(C, p) == n for C in combinations(B, n)))


def identity(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def dot(b, x, p):
    return sum(a * c for a, c in zip(b, x)) % p


def one(n):
    return {(0,) * n: 1}


def add_term(poly, u, a, p):
    a = (poly.get(u, 0) + a) % p
    if a:
        poly[u] = a
    else:
        poly.pop(u, None)


def multiply(poly, b, p, truncate=True):
    """Sparse polynomial times a linear form. Drop monomials in (X_j^p)."""
    out = {}
    for u, c in poly.items():
        for j, a in enumerate(b):
            if a and (not truncate or u[j] + 1 < p):
                v = u[:j] + (u[j] + 1,) + u[j + 1:]
                add_term(out, v, c * a, p)
    return out


def times_rows(poly, B, indices, p, truncate=True):
    for j in indices:
        poly = multiply(poly, B[j], p, truncate)
        if not poly:
            break
    return poly


def value(poly, x, p):
    s = 0
    for u, c in poly.items():
        for a, b in zip(x, u):
            c = c * pow(a, b, p) % p
        s += c
    return s % p


def span_test(B, p, indices, k):
    # Independent check in the ordinary polynomial ring, even for k >= p.
    n = len(B[0])
    polys = [times_rows(one(n), B, J, p, False)
             for J in combinations(indices, k)]
    columns = sorted({u for f in polys for u in f})
    dim = comb(n + k - 1, k)
    check(len(columns) == dim and
          rank(([f.get(u, 0) for u in columns] for f in polys), p) == dim,
          "squarefree products do not span")


def derivative_test(B, p, e, quotients):
    for j in range(len(B[0])):
        out = {}
        for i, f in quotients.items():
            for u, c in f.items():
                add_term(out, u, c * e[i] * B[i][j], p)
        check(not out, "derivative identity fails")


def check_minimal(B, p, e, quotients):
    n = len(B[0])
    k = len(quotients) - n
    check(k >= 1, "independent forms have a minimal zero")
    derivative_test(B, p, e, quotients)
    for i, f in quotients.items():
        check(f and not multiply(f, B[i], p), "bad deletion product")
        others = tuple(a for a in quotients if a != i)
        for J in combinations(others, k):
            check(not times_rows(f, B, J, p), "annihilation fails")
    check(sum(e) - 1 + k > n * (p - 1), "socle inequality fails")


def power_table(B, p):
    """All exponent vectors. Each predecessor occurs earlier in lexicographic order."""
    n, m = len(B[0]), len(B)
    tab = {}
    for e in product(range(p), repeat=m):
        i = next((a for a in range(m) if e[a]), None)
        if i is None:
            tab[e] = one(n)
        else:
            prev = e[:i] + (e[i] - 1,) + e[i + 1:]
            tab[e] = multiply(tab[prev], B[i], p)
    return tab


def deletions(tab, e):
    return {i: tab[e[:i] + (a - 1,) + e[i + 1:]]
            for i, a in enumerate(e) if a}


def polynomial_audit():
    counts = [0] * 5
    dependent = identity(3) + ((1, 1, 1), (1, 1, 2))
    check(not mds(dependent, 5), "dependent triple passed rank test")
    # Projectively normalize the first n rows to an identity and each
    # remaining row to first entry 1. Enumerate all indicated completions.
    for p, n, m in ((2, 2, 3), (3, 2, 4), (3, 3, 4), (5, 2, 4),
                    (5, 2, 6), (5, 3, 5)):
        choices = [(1,) + tail for tail in product(range(1, p), repeat=n - 1)]
        for extra in combinations(choices, m - n):
            B = identity(n) + extra
            if not mds(B, p):
                continue
            counts[0] += 1
            for i in range(m):
                span_test(B, p, [j for j in range(m) if i != j], m - n)
            tab = power_table(B, p)
            for e, f in tab.items():
                counts[1] += 1
                total = sum(e) + sum(a > 0 for a in e)
                if total <= n * p + 1:
                    counts[2] += 1
                    check(f, "vanishing inside certified region")
                if not f:
                    q = deletions(tab, e)
                    if all(q.values()):
                        counts[3] += 1
                        check_minimal(B, p, e, q)
                        counts[4] += int(total == n * p + 2)
    check(min(counts) > 0, "empty polynomial audit")
    print("Polynomial audit: matrices=%d vectors=%d certified=%d minimal_zeros=%d tight_zeros=%d"
          % tuple(counts))


def solution_masks(B, p):
    """Bit j represents the j-th vector of the Cartesian grid."""
    table = [[0] * p for _ in B]
    n = len(B[0])
    for j, x in enumerate(product(range(p), repeat=n)):
        for b, row in zip(B, table):
            row[dot(b, x, p)] |= 1 << j
    return table


def grid_audit():
    counts = [0] * 5
    for p, B in ((2, identity(2) + ((1, 1),)),
                 (3, identity(2) + ((1, 1), (1, 2))),
                 (3, identity(3) + ((1, 1, 1),)),
                 (5, identity(2) + ((1, 1), (1, 2)))):
        check(mds(B, p), "grid matrix")
        n, m = len(B[0]), len(B)
        all_x = (1 << (p ** n)) - 1
        menus = []
        for row in solution_masks(B, p):
            menu = []
            for mask in range(1, 1 << p):
                allowed = [row[a] for a in range(p) if mask >> a & 1]
                menu.append((len(allowed) - 1, sum(allowed), allowed))
            menus.append(menu)
        for case in product(*menus):
            counts[0] += 1
            sol = all_x
            surplus = 1 - (m - n) * p
            for w, mask, _ in case:
                sol &= mask
                surplus += w
            if surplus >= 0:
                counts[1] += 1
                check(sol, "empty certified grid intersection")
            if not sol:
                counts[2] += 1
                counts[3] += int(surplus == -1)
            if p <= 3:
                for t in range(1, n):
                    for chosen in combinations(case, t):
                        if sum(c[0] for c in chosen) <= surplus:
                            for fixed in product(*(c[2] for c in chosen)):
                                tmp = sol
                                for fiber in fixed:
                                    tmp &= fiber
                                check(tmp, "prescription does not extend")
                                counts[4] += 1
    check(min(counts) > 0, "empty grid audit")
    print("Grid audit: list_tuples=%d certified=%d infeasible=%d tight_failures=%d prescriptions=%d"
          % tuple(counts))


def balanced(p):
    check(prime(p) and p % 4 == 3, "prime class")
    a = (p - 3) // 4
    first = set(range(2 * a + 2))
    third = set(range(a + 1)) | set(range(3 * a + 2, p))
    last = set(range(2 * a + 1, p))
    return identity(2) + ((1, 1), (1, 2)), (first, first, third, last)


def count_points(B, p, S):
    return sum(all(dot(b, x, p) in L for b, L in zip(B, S))
               for x in product(range(p), repeat=len(B[0])))


def sharpness_audit():
    cases = fixes = 0
    for p in range(3, 128, 4):
        if not prime(p):
            continue
        B, S = balanced(p)
        check(mds(B, p) and all(len(L) * 2 == p + 1 for L in S), "balance")
        check(sum(len(L) - 1 for L in S) == 2 * p - 2, "one-unit gap")
        check(count_points(B, p, S) == 0, "balanced obstruction")
        cases += 1
        # Adding any single missing symbol must repair the instance.
        masks = solution_masks(B, p)
        for i in range(4):
            other = (1 << (p * p)) - 1
            for j in range(4):
                if j != i:
                    other &= sum(masks[j][a] for a in S[j])
            for a in set(range(p)) - S[i]:
                check(other & masks[i][a], "one-symbol repair")
                fixes += 1
    check(cases > 1 and fixes > 0, "no sharpness tests")
    print("Balanced sharpness: primes=%d one_symbol_repairs=%d" % (cases, fixes))


def twisted(p, n, m):
    return tuple(tuple(pow(t, a, p) for a in (*range(n - 1), n))
                 for t in range(1, m + 1))


def outside_grs():
    p, n, m = 17, 3, 6
    B = twisted(p, n, m)
    check(mds(B, p), "twisted minors")
    squares = [[b[i] * b[j] % p for b in B] for i in range(n) for j in range(i, n)]
    check(rank(squares, p) == 2 * n, "Schur square rank")
    # Four size-9 lists and two size-10 lists give equality in the budget.
    S = tuple({(i * i + (i + 1) * j) % p for j in range(9 + (i >= 4))}
              for i in range(m))
    check(sum(len(L) - 1 for L in S) == p * (m - n) - 1, "budget equality")
    sol = count_points(B, p, S)
    check(sol, "non-GRS instance")
    e = tuple(p - len(L) for L in S)
    f = times_rows(one(n), B, (i for i, a in enumerate(e) for _ in range(a)), p)
    check(f and all(sum(u) == sum(e) and max(u) < p for u in f), "twisted product")
    print("Non-GRS grid: p=17 n=3 m=6 square_rank=6 surviving_terms=%d solutions=%d"
          % (len(f), sol))


def subgroup_audit():
    p, n = 293, 4
    check(prime(p) and p > n * comb(2 * n, n) + 2 * n, "completion bound")
    H = [x for x in range(1, p) if pow(x, n, p) == 1]
    check(len(H) == n, "subgroup size")
    B = identity(n) + tuple(((-a) % p, 1, pow(i, 3, p), pow(i, 5, p))
                             for i, a in enumerate(H, 3))
    check(mds(B, p), "subgroup minors")
    square = [[b[i] * b[j] for b in B] for i in range(n) for j in range(i, n)]
    check(rank(square, p) == 2 * n, "subgroup square rank")
    sizes = [n, n] + [1] * (n - 2) + [p - 1] * n
    check(sum(s - 1 for s in sizes) == n * p - 2, "subgroup deficit")
    for x, y in product(H, repeat=2):
        word = (x, y) + (0,) * (n - 2)
        check(sum(dot(b, word, p) == 0 for b in B[n:]) == 1, "wrong miss count")
    print("Subgroup obstruction: p=293 n=4 m=8 minors=70 square_rank=8 candidates=16 misses=1")


def rounding_audit():
    tests = 0
    for p in range(3, 252):
        if not prime(p):
            continue
        for n in range(2, p):
            m = 2 * n
            for s, coeff, limit in (((p + 1) // 2, 1, 2), ((p - 1) // 2, 3, 6)):
                cost = p - s + 1
                r = min(m, (n * p + 1) // cost)
                gap = Fraction(coeff * m - 2, p + coeff)
                check(m - r == -(-gap.numerator // gap.denominator) <= limit,
                      "half-rate ceiling")
                check(r >= n and r * cost <= n * p + 1, "puncturing")
                tests += 1
    print("Half-rate rounding: parameter_cases=%d miss_caps=2,6" % tests)


def reject(name, test, reason):
    try:
        test()
    except AssertionError as err:
        check(str(err) == reason, "unexpected failure: " + name)
        print("REJECT " + name + " | " + reason)
    else:
        raise AssertionError("negative control accepted: " + name)


def negative_controls():
    p = 7
    B, S = balanced(p)
    e = (3, 3, 3, 3)
    tab = power_table(B, p)
    q = deletions(tab, e)
    check(not tab[e] and all(q.values()), "minimal zero fixture")
    check_minimal(B, p, e, q)
    reject("lower list budget by one",
           lambda: check(count_points(B, p, S), "empty balanced intersection"),
           "empty balanced intersection")
    reject("degree alone through n(p-1)",
           lambda: check(tab[e], "zero truncated product"), "zero truncated product")
    reject("omit a derivative summand",
           lambda: derivative_test(B, p, e, {i: q[i] for i in (1, 2, 3)}),
           "derivative identity fails")
    reject("shorten annihilator length by one",
           lambda: check(not multiply(q[0], B[1], p), "nonzero deletion times one form"),
           "nonzero deletion times one form")
    bad = ((1, 0), (1, 0), (0, 1))
    L = ({0, 1}, {2, 3, 4}, set(range(5)))
    check(rank(bad, 5) == 2 and not mds(bad, 5) and sum(len(A) - 1 for A in L) >= 4,
          "non-MDS fixture")
    reject("use full column rank alone",
           lambda: check(count_points(bad, 5, L), "incompatible repeated row"),
           "incompatible repeated row")
    reject("allow a repeated direction in the basis lemma",
           lambda: span_test(bad, 5, (0, 1), 1), "squarefree products do not span")
    empty = (set(), set(range(5)), set(range(5)))
    C = identity(2) + ((1, 1),)
    check(mds(C, 5) and sum(len(A) - 1 for A in empty) >= 4, "empty-list fixture")
    reject("remove nonempty-list assumption",
           lambda: check(count_points(C, 5, empty), "empty list blocks all words"),
           "empty list blocks all words")
    # X^p vanishes in the graded quotient but represents X as a function.
    g = times_rows(one(1), ((1,),), [0] * 5, 5, False)
    check(value(g, (1,), 5) == 1, "ordinary evaluation")
    reject("identify graded and functional reductions",
           lambda: check(value(g, (1,), 5) == value({}, (1,), 5), "different evaluations"),
           "different evaluations")


if __name__ == "__main__":
    print("PC-7271 | exact finite checks")
    polynomial_audit()
    grid_audit()
    sharpness_audit()
    outside_grs()
    subgroup_audit()
    rounding_audit()
    negative_controls()
    print("PASS | all audits passed and all 8 negative controls failed as intended")
