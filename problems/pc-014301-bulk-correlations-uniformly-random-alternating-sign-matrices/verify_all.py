"""Exact finite checks for PC-014301. Python 3, standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import factorial, isqrt, prod


class FailedCheck(Exception):
    pass


def check(ok, explanation):
    if not ok:
        raise FailedCheck(explanation)


def reject(name, test):
    try:
        test()
    except FailedCheck as exc:
        print("REJECTED", name, "-", exc)
        return
    raise FailedCheck("undetected mutation " + name)


BITS = (0, 1)
TYPES = tuple((l, b, s, d) for l, b, s, d in product(BITS, repeat=4)
              if s - l == d - b)
CUT = {(l, b): tuple(v for v in TYPES if v[:2] == (l, b))
       for l, b in product(BITS, repeat=2)}


def scan(n, restrictions=(), mutation="", perimeter=None):
    """Return event count. Each restriction is (row, col, set of types).
    Perimeter if present is four sequences of edge bits, in increasing
    coordinate order, first and last rows then first and last columns.
    """
    if perimeter is None:
        perimeter = ((0,) * n, (1,) * n, (0,) * n, (1,) * n)
    top, bottom, left, right = perimeter
    pack = lambda seq: sum(x << i for i, x in enumerate(seq))
    allowed = {}
    if mutation == "drop_last":
        restrictions = restrictions[:-1]
    for i, j, kinds in restrictions:
        allowed.setdefault((i, j), set(TYPES)).intersection_update(kinds)
    rules = CUT
    if mutation == "reverse_bit":
        rules = {(l, b): tuple((l, b, s, d) for s, d in product(BITS, repeat=2)
                              if s - l == b - d)
                 for l, b in product(BITS, repeat=2)}
    row = {pack(top): 1}
    for i in range(1, n + 1):
        dp = {(mask, left[i-1]): count for mask, count in row.items()}
        for j in range(1, n + 1):
            bit = 1 << (j - 1)
            constraint = allowed.get((i, j))
            nxt = defaultdict(int)
            for (mask, l), count in dp.items():
                b = int(bool(mask & bit))
                for v in rules[l, b]:
                    s, d = v[2:]
                    if mutation == "no_minus" and d < b:
                        continue
                    observed = v
                    if mutation == "flip_sign" and b != d:
                        observed = (s, d, l, b)
                    if mutation == "transpose":
                        observed = (b, l, d, s)
                    if constraint is None or observed in constraint:
                        nxt[mask ^ bit if d != b else mask, s] += count
            dp = nxt
        goal = 0 if mutation == "wrong_carry" else right[i-1]
        row = {mask: v for (mask, carry), v in dp.items() if carry == goal}
    return row.get(pack(bottom), 0)


def signs(*values):
    return frozenset(v for v in TYPES if v[3] - v[1] in values)


def bulk(n, value_set):
    k = (n + 1) // 2
    return [(k, k, signs(*value_set))]


def alternating(word):
    nonzero = [x for x in word if x]
    return (len(nonzero) % 2 == 1 and
            all(x == (-1)**i for i, x in enumerate(nonzero)))


def direct(n):
    """Independent recursion on literal ASM rows, checking column words."""
    rows = [row for row in product((-1, 0, 1), repeat=n) if alternating(row)]

    def visit(mat, sums):
        if len(mat) == n:
            if all(alternating(c) for c in zip(*mat)):
                yield mat
            return
        for row in rows:
            new = tuple(a + b for a, b in zip(sums, row))
            if all(x in BITS for x in new):
                yield from visit(mat + (row,), new)

    yield from visit((), (0,) * n)


def get_type(mat, i, j):
    l = sum(mat[i-1][:j-1])
    b = sum(row[j-1] for row in mat[:i-1])
    a = mat[i-1][j-1]
    return l, b, l + a, b + a


def asm_total(n):
    # Independent numerical benchmark from the ASM product formula.
    value = prod(F(factorial(3*k+1), factorial(n+k)) for k in range(n))
    check(value.denominator == 1, "nonintegral product")
    return value.numerator


def finite():
    n_one = n_pair = 0
    for n in range(1, 6):
        matrices = list(direct(n))
        check(len(matrices) == scan(n) == asm_total(n), "ASM totals")
        sites = list(product(range(1, n+1), repeat=2))
        for u in sites:
            ref = Counter(get_type(mat, *u) for mat in matrices)
            for v in TYPES:
                check(scan(n, [(*u, {v})]) == ref[v], "oriented vertex")
                n_one += 1
        inner = [u for u in sites if all(1 < j < n for j in u)]
        for u, v in combinations_with_replacement(inner, 2):
            ref = Counter((m[u[0]-1][u[1]-1], m[v[0]-1][v[1]-1])
                          for m in matrices)
            for a, b in product((-1, 0, 1), repeat=2):
                query = [(*u, signs(a)), (*v, signs(b))]
                check(scan(n, query) == ref[a, b], "joint entry event")
                n_pair += 1
        if n == 5:
            query = [(2, 3, signs(0)), (3, 3, signs(-1)), (4, 3, signs(1))]
            ref = sum(all(get_type(m, i, j) in types for i, j, types in query)
                      for m in matrices)
            check(scan(n, query) == ref, "three restrictions")
    print("PASS direct ASM orders 1..5, six-type queries", n_one,
          "joint entry queries", n_pair, "and a triple")
    print("odd n | total | center + | center - | exact P(nonzero)")
    for n in range(1, 16, 2):
        total = scan(n)
        plus = scan(n, bulk(n, [1]))
        minus = scan(n, bulk(n, [-1]))
        check(total == asm_total(n), "product enumeration")
        check(total == plus + minus + scan(n, bulk(n, [0])), "partition")
        print(n, total, plus, minus, F(plus + minus, total), sep=" | ")


def edge(x, y):
    return tuple(b-a for a, b in zip(x, y))


def boundary(m):
    return tuple((i, j) for i, j in product(range(m+1), repeat=2)
                 if i in (0, m) or j in (0, m))


def perimeter_data(m, h):
    def line(seq):
        return edge(seq[:-1], seq[1:])
    return tuple(line([h[i, j] for j in range(m+1)]) for i in (0, m)) + \
        tuple(line([h[i, j] for i in range(m+1)]) for j in (0, m))


def square_table(m):
    """All normalized heights on the square, no initial boundary constraint."""
    rim = boundary(m)
    sites = list(product(range(m+1), repeat=2))
    h = {(0, 0): 0}
    table = Counter()

    def fill(k):
        if k == len(sites):
            table[tuple(h[u] for u in rim)] += 1
            return
        i, j = sites[k]
        preds = []
        if i:
            preds.append(h[i-1, j])
        if j:
            preds.append(h[i, j-1])
        for a in range(max(preds), min(preds)+2):
            h[i, j] = a
            fill(k+1)

    fill(1)
    for b, num in table.items():
        data = perimeter_data(m, dict(zip(rim, b)))
        check(scan(m, perimeter=data) == num, "perimeter count")
    return table


def check_jensen(table, perims):
    k = len(perims)
    sums = tuple(map(sum, zip(*perims)))
    rounded = [tuple((x+i)//k for x in sums) for i in range(k)]
    check(prod(table[b] for b in perims) <= prod(table[b] for b in rounded),
          "common-offset Jensen inequality")


def boundary_tests():
    tables = {m: square_table(m) for m in (1, 2, 3)}
    print("PASS free square sides 1..3 (perimeters, heights)",
          [(len(t), sum(t.values())) for t in tables.values()])
    count = 0
    triples = 0
    for m in (2, 3):
        tab = tables[m]
        perims = sorted(tab)
        selected = perims if m == 2 else perims[::13]
        for b, c in combinations_with_replacement(selected, 2):
            for shift in (-1, 0, 1):
                shifted = tuple(x+shift for x in c)
                lo = tuple(map(min, b, shifted))
                hi = tuple(map(max, b, shifted))
                norm = lambda v: tuple(x-v[0] for x in v)
                check(tab[b]*tab[c] <= tab[norm(lo)]*tab[norm(hi)],
                      "min/max inequality")
                count += 1
            check_jensen(tab, [b, c])
        for group in combinations_with_replacement(selected, 3):
            check_jensen(tab, group)
            triples += 1
    print("PASS min/max pairs with shifts", count, "Jensen triples", triples)
    # At the balanced slope exp(e)=(4/3)^(3/2). Test (9) without logs.
    for m in range(1, 13):
        nums = []
        for u in (0, 1):
            h = {(i, j): (i+j+u)//2 for i, j in boundary(m)}
            nums.append(scan(m, perimeter=perimeter_data(m, h)))
        value = prod(nums)
        check(value * 3**(3*m*m) <= 4**(3*m*m)
              <= value * 3**(3*m*m) * 2**(8*m), "affine bounds")
    print("PASS balanced affine entropy sandwich sides 1..12")
    return tables[2]


def geometry():
    # Check the differential identity for a grid of integer Jacobians.
    n = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        det = a*d-b*c
        for x, y in ((1, 0), (0, 1), (1, 1), (-2, 1)):
            lhs = (a*x+b*y)*(-d*x+c*y) + (c*x+d*y)*(b*x-a*y)
            check(lhs == -det*(x*x+y*y), "conjugate differential sign")
            n += 1
    print("PASS conjugate differential samples", n)


def atan_bounds(inv, terms=36):
    # Alternating series, x=1/inv.
    s = sum(F((-1)**j, (2*j+1)*inv**(2*j+1)) for j in range(terms))
    t = s + F((-1)**terms, (2*terms+1)*inv**(2*terms+1))
    return min(s, t), max(s, t)


def check_decomposition(last=-5):
    # Multiply by (1+z)^2(3+z) with z=y^2.
    coeff = tuple(4*a-2*b+last*c for a, b, c in
                  zip((3, 4, 1), (3, 1, 0), (1, 2, 1)))
    check(coeff == (1, 4, -1), "pressure rational integrand")


def integral_bounds(K=112):
    # Integrate the original rational function. Expand in z=1-y^2.
    # Denominator reciprocal = (1-z/2)^(-2)(1-z/4)^(-1)/16.
    # Truncate total degree at K. Numerator in y is nonnegative and <= 5.
    moments = [F(1)]
    for k in range(1, K+3):
        moments.append(moments[-1]*F(2*k, 2*k+1))
    # Numerator = 4-2z-z^2. The moments integrate z^k on 0<=y<=1.
    value = F()
    for k in range(K+1):
        coeff = F(sum((i+1)*2**i for i in range(k+1)), 16*4**k)
        value += coeff*(4*moments[k]-2*moments[k+1]-moments[k+2])
    # Coeff(k) <= (k+1)/(8*2^k), sum from K+1 gives (K+3)/(8*2^K).
    return value, value+F(5*(K+3), 8*2**K)


def constants():
    check_decomposition()
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pl, ph = 16*a-4*d, 16*b-4*c  # Machin
    scale = 10**48
    t = isqrt(3*scale*scale)
    sl, sh = F(t, scale), F(t+1, scale)
    check(3 < pl < ph < 4 and sl*sl < 3 < sh*sh, "base intervals")
    low = sl*(F(3, 2)-1/pl)-F(5, 3)
    high = sh*(F(3, 2)-1/ph)-F(5, 3)
    il, ih = integral_bounds()
    il, ih = 6*il/(ph*sh), 6*ih/(pl*sl)
    check(max(low, il) <= min(high, ih), "quadrature and closed form overlap")
    check(0 < ih-il < F(1, 10**29), "quadrature width")
    L = 380080649264857
    check(F(L, 10**15) < min(low, il) < max(high, ih) < F(L+1, 10**15),
          "central density interval")
    print("PASS p in (0.380080649264857, 0.380080649264858)")
    print("PASS positive-series integral enclosure width < 10^-29 and closed form")


def negatives(tab):
    reject("reversed bit conservation",
           lambda: check(scan(3, mutation="reverse_bit") == 7, "order 3 total"))
    reject("suppressed negative turns",
           lambda: check(scan(3, mutation="no_minus") == 7, "order 3 total"))
    reject("wrong final carry",
           lambda: check(scan(4, mutation="wrong_carry") == 42, "order 4 total"))
    reject("sign exchanged at observation",
           lambda: check(scan(3, bulk(3, [-1]), "flip_sign") == 1, "middle minus"))
    u = [(2, 2, signs(1)), (2, 3, signs(-1))]
    ref = sum(m[1][1] == 1 and m[1][2] == -1 for m in direct(4))
    reject("missing second restriction",
           lambda: check(scan(4, u, "drop_last") == ref, "joint count"))
    v = (0, 1, 0, 1)
    ref = sum(get_type(m, 2, 3) == v for m in direct(4))
    reject("transposed edge labels",
           lambda: check(scan(4, [(2, 3, {v})], "transpose") == ref,
                         "oriented zero count"))
    # Exchange a single count for an artificially large one off the rounded chain.
    pair = next((b, c) for b, c in product(tab, repeat=2)
                if max(abs(x-y) for x, y in zip(b, c)) >= 2)
    corrupted = tab.copy()
    corrupted[pair[0]] *= 100
    reject("inflated boundary filling count",
           lambda: check_jensen(corrupted, pair))
    reject("wrong pressure coefficient", lambda: check_decomposition(-4))
    print("PASS 8/8 negative controls rejected")


def main():
    print("PC-014301 | deterministic finite and interval checks")
    finite()
    tab = boundary_tests()
    geometry()
    constants()
    negatives(tab)
    print("PASS all checks (no claim of machine proof of asymptotic theorems)")


if __name__ == "__main__":
    main()

