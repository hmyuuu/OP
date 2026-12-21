#!/usr/bin/env python3
"""Exact, offline checks of the finite claims in proof.md. Python 3 stdlib."""
from collections import Counter, deque
from fractions import Fraction
from itertools import permutations, product
from math import comb
import sys


class CheckFailed(Exception):
    pass


def check(condition, message):
    if not condition:
        raise CheckFailed(message)


def reject(name, operation, expected):
    try:
        operation()
    except CheckFailed as exc:
        check(str(exc) == expected, "wrong rejection for " + name)
        print("EXPECTED REJECTION |", name, "|", exc)
    else:
        raise CheckFailed("negative control was accepted: " + name)


def orbit(start, actions):
    seen = {start}
    pending = deque([start])
    while pending:
        x = pending.popleft()
        for act in actions:
            y = act(x)
            if y not in seen:
                seen.add(y)
                pending.append(y)
    return seen


# A 2 by 2 monomial matrix recorded as the two images (row, exponent of zeta_8).
def monomial_mul(g, h):
    return tuple((g[i][0], (g[i][1] + e) % 8) for i, e in h)


def ising():
    identity = ((0, 0), (1, 0))
    a = ((0, 7), (1, 3))
    b = ((1, 7), (0, 7))
    group = orbit(identity, [lambda x: monomial_mul(a, x),
                             lambda x: monomial_mul(b, x)])
    check(len(group) == 16, "wrong Ising pure order")
    check(all(monomial_mul(g, h) in group for g in group for h in group),
          "Ising pure image not closed")
    values = {None if g[0][0] else g[0][1] for g in group}
    check(values == {None} | set(range(8)), "wrong Ising vacuum values")
    print("PASS | Ising | <sigma_1^2,sigma_2^2> order 16 | vacuum values 0 and all 8th roots")


# Elements of Q(zeta_5) used below have integral coefficients in the power basis.
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
ZETA = (0, 1, 0, 0)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def mul(a, b):
    c = [0] * 5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[(i + j) % 5] += x * y
    return tuple(v - c[4] for v in c[:4])


def zpower(k):
    x = ONE
    for _ in range(k % 5):
        x = mul(x, ZETA)
    return x


def galois(a, k):
    b = ZERO
    for i, x in enumerate(a):
        b = add(b, tuple(x * u for u in zpower(i * k)))
    return b


def mm(a, b):
    return tuple(add(mul(a[2*i], b[j]), mul(a[2*i+1], b[j+2]))
                 for i in range(2) for j in range(2))


def check_real_trace(a):
    """Necessary finite-order bound for a determinant-one trace in Q(zeta_5)^+."""
    # a = c + b*(zeta + zeta^-1) = (2c-b + b*sqrt(5))/2.
    check(a[1] == 0 and a[2] == a[3], "non-real trace")
    b = -a[2]
    c = a[0] + b
    # max of the two absolute values is (|2c-b|+|b|*sqrt(5))/2.
    residual = 4 - abs(2*c-b)
    check(residual >= 0 and residual**2 >= 5*b*b, "a conjugate trace exceeds 2")


def fib():
    identity = (ONE, ZERO, ZERO, ONE)
    r = add(ZETA, zpower(-1))
    check(add(mul(r, r), r) == ONE, "golden equation")
    f = (r, r, ONE, neg(r))
    braiding = (zpower(-2), ZERO, ZERO, neg(zpower(-1)))
    other = mm(mm(f, braiding), f)
    check(mm(f, f) == identity, "F squared")
    check(mm(mm(braiding, other), braiding) == mm(mm(other, braiding), other),
          "Fibonacci braid relation")
    a, b = mm(braiding, braiding), mm(other, other)
    binv = mm(mm(f, (zpower(-1), ZERO, ZERO, zpower(-3))), f)
    check(mm(b, binv) == identity, "pure inverse")
    w = mm(a, binv)
    det = add(mul(w[0], w[3]), neg(mul(w[1], w[2])))
    tr = add(w[0], w[3])
    root5 = add(ONE, add(r, r))  # 1+4 cos(2 pi/5) is positive
    two = add(ONE, ONE)
    check(mul(root5, root5) == (5, 0, 0, 0), "sqrt(5) identity")
    check(det == ONE and tr == add(two, neg(root5)), "pure word determinant/trace")
    check(galois(tr, 2) == add(two, root5), "wrong Galois trace")
    check(mm(w, w) == tuple(add(mul(tr, x), neg(y)) for x, y in zip(w, identity)),
          "scalar recurrence")
    print("PASS | Fibonacci | pure word A B^-1 | det 1 | trace 2-sqrt(5) | conjugate 2+sqrt(5)")
    for k in range(5):
        check_real_trace(add(zpower(k), zpower(-k)))
    reject("finite Fibonacci pure image", lambda: check_real_trace(tr),
           "a conjugate trace exceeds 2")


def compose(p, q):
    return tuple(p[i] for i in q)


def inverse(p):
    y = [0] * len(p)
    for i, j in enumerate(p):
        y[j] = i
    return tuple(y)


def conjugate(g, p):
    return compose(compose(g, p), inverse(g))


def even(p):
    return sum(x > y for j, x in enumerate(p) for y in p[j+1:]) % 2 == 0


def class_double():
    e = tuple(range(5))
    gset = {p for p in permutations(e) if even(p)}
    check(len(gset) == 60 and all(compose(x, y) in gset for x in gset for y in gset),
          "A5 enumeration")
    cycle = (1, 2, 3, 4, 0)
    cl = {conjugate(g, cycle) for g in gset}
    check(len(cl) == 12 and {inverse(x) for x in cl} == cl, "wrong class")
    words = set()
    for x, y, z in product(cl, repeat=3):
        t = inverse(compose(compose(x, y), z))
        if t in cl:
            words.add((x, y, z, t))
    check(len(words) == 636, "number of product-one tuples")
    index, reps = {}, []
    for w in sorted(words):
        if w in index:
            continue
        conj = {tuple(conjugate(g, x) for x in w) for g in gset}
        check(conj <= words and conj.isdisjoint(index), "bad conjugacy orbit")
        index.update(dict.fromkeys(conj, len(reps)))
        reps.append(w)
    sizes = Counter(index.values())
    check(len(reps) == 13 and set(index) == words, "wrong orbit space")

    def crossing(w, j):
        a, b = w[j:j+2]
        return w[:j] + (conjugate(a, b), a) + w[j+2:]

    def perm(j):
        p = tuple(index[crossing(w, j)] for w in reps)
        check(sorted(p) == list(range(len(reps))), "Hurwitz map not bijective")
        check(all(index[crossing(w, j)] == p[index[w]] for w in words),
              "crossing does not descend")
        return p

    first, second, third = (perm(i) for i in range(3))
    for a, b in ((first, second), (second, third)):
        check(compose(a, compose(b, a)) == compose(b, compose(a, b)), "braid relation")
    check(compose(first, third) == compose(third, first), "far commutativity")
    a, b = compose(first, first), compose(second, second)
    support = frozenset(i for i, w in enumerate(reps) if compose(w[0], w[1]) == e)

    def weight(s):
        return sum(sizes[i] for i in s)

    check(len(support) == 4 and weight(support) == 144, "cup vector")
    translates = orbit(support, [lambda s: frozenset(a[i] for i in s),
                                 lambda s: frozenset(b[i] for i in s)])
    check(all(weight(s) == 144 for s in translates), "wrong translated norm")
    counts = Counter(Fraction(weight(s & support), 144) for s in translates)
    expected = {Fraction(1): 1, Fraction(7, 12): 16, Fraction(1, 6): 28}
    check(len(translates) == 45 and counts == expected, "wrong vacuum overlaps")
    print("PASS | D(A5) | 636 tuples | block dimension 13 | neutral projector rank 4 | orbit 45")
    print("PASS | D(A5) | vacuum values and counts |",
          ", ".join(f"{v} ({counts[v]})" for v in sorted(counts)))
    bad = dict(expected)
    bad[Fraction(1, 6)] -= 1
    reject("altered overlap count", lambda: check(counts == bad, "wrong vacuum overlaps"),
           "wrong vacuum overlaps")


def loss(n):
    possible = {0}
    for m in n:
        possible = {p + k * (m-k) for p in possible for k in range(m+1)}
    return possible


def fusion():
    # Cross-check the dynamic computation by enumerating individual signs.
    for n in product(range(4), repeat=3):
        brute = set()
        for signs in product((1, -1), repeat=sum(n)):
            start, gap = 0, 0
            for m in n:
                total = sum(signs[start:start+m])
                gap += m*m - total*total
                start += m
            check(gap % 4 == 0, "loss integrality")
            brute.add(gap // 4)
        check(brute == loss(n), "loss enumeration")
    check(loss([2, 1]) & loss([3]) == {0}, "loss intersection example")
    # A5 character values represented as pairs x+y phi, phi^2=1+phi.
    rows = [
        [1, 1, 1, 1, 1],
        [3, -1, 0, (0, 1), (1, -1)],
        [3, -1, 0, (1, -1), (0, 1)],
        [4, 0, 1, -1, -1],
        [5, 1, -1, 0, 0],
    ]
    rows = [[(v, 0) if isinstance(v, int) else v for v in row] for row in rows]
    sizes = [1, 15, 20, 12, 12]
    labels = range(5)
    dims = [row[0][0] for row in rows]

    def inner(indices):
        x = y = 0
        for j, size in enumerate(sizes):
            a, b = 1, 0
            for i in indices:
                c, d = rows[i][j]
                a, b = a*c+b*d, a*d+b*c+b*d
            x += size*a
            y += size*b
        check(y == 0 and x % 60 == 0, "character integrality")
        return x // 60

    check(all(inner((i, j)) == int(i == j) for i, j in product(labels, repeat=2)),
          "character orthogonality")
    table = {(i, j): tuple(inner((i, j, k)) for k in labels)
             for i, j in product(labels, repeat=2)}
    for (i, j), n in table.items():
        check(min(n) >= 0 and sum(x*y for x, y in zip(n, dims)) == dims[i]*dims[j],
              "fusion dimensions")
    for i, j, k, l in product(labels, repeat=4):
        check(sum(table[i, j][v]*table[v, k][l] for v in labels) ==
              sum(table[j, k][v]*table[i, v][l] for v in labels), "associativity")
    # All characters are real, so here the two loss sets are equal.
    partners = [{a for a in labels if loss(table[x, a]) - {0}} for x in labels]
    check(table[3, 4] == (0, 1, 1, 1, 2) and table[4, 4] == (1, 1, 1, 2, 2),
          "A5 products with repeated constituents")
    check(partners == [set(), set(), set(), {4}, {3, 4}], "A5 repeated partners")

    def generate(seed):
        t = seed | {0}
        while True:
            u = t | {z for i in t for j in t for z in labels if table[i, j][z]}
            if u == t:
                return t
            t = u

    for x, y in product(labels, repeat=2):
        check(generate(set(labels) - partners[x] - partners[y]) == set(labels),
              "A5 common clean generation")
    print("PASS | 64 loss profiles checked by signs | A5 fusion | all 25 common clean sets generate")


def congruence_search():
    # A test of the linear-algebra algorithm only, not categorical data.
    # The unipotent [[1,1],[0,1]] has coefficient f(n)=1+n on (1,1).
    # Take the group modulo 3, tensor the augmented column (1+n,1,1)
    # with its regular basis vector, and find a witness using independent columns.
    def run(slope):
        pivots = {}
        queue = deque([(0, 0)])
        while queue:
            n, length = queue.popleft()
            vector = [Fraction(0)] * 9
            j = 3 * (n % 3)
            vector[j:j+3] = map(Fraction, [1+n, 1, 1])
            if slope * (vector[0] - vector[2]):
                return length
            for i, basis in sorted(pivots.items()):
                factor = vector[i]
                vector = [v-factor*u for v, u in zip(vector, basis)]
            if any(vector):
                i = next(k for k, v in enumerate(vector) if v)
                pivots[i] = [v/vector[i] for v in vector]
                queue.extend([(n+1, length+1), (n-1, length+1)])
        return None

    check(run(1) == 3 and run(0) is None, "congruence search")
    for q in range(1, 81):
        for j in range(1, q):
            x = Fraction(comb(q-1, j) * 3**j, j+1)
            check(x.numerator % 3 == 0 and x.denominator % 3, "3-adic binomial check")
    print("PASS | augmented span search | shortest changing kernel word length 3 | constant control passes")


def arithmetic():
    def dong(n):
        exponents = []
        p = 2
        while p*p <= n:
            k = 0
            while n % p == 0:
                n //= p
                k += 1
            if k:
                exponents.append(k)
            p += 1
        if n > 1:
            exponents.append(1)
        return sum(k > 1 for k in exponents) <= 2 or exponents == [2, 2, 2]

    for h, threshold, fraction in [(1, 1800, Fraction(1799, 3600)),
                                   (2, 900, Fraction(899, 1800))]:
        first = next(i for i in range(1, 1801) if not dong(h*i))
        check(first == threshold, "index bound")
        check(Fraction(first-1, 2*first) == fraction, "repeated partner fraction")
        print(f"PASS | h={h} | first index outside Dong test {first} | row threshold {fraction}")
    # The illustrative A5 double has dimension |A5|^2. Its neutral component
    # for the full electric subcategory has dimension one.
    check(not dong(3600) and 3600 == 60**2, "A5 comparison")


def main():
    if sys.flags.optimize:
        raise SystemExit("Run without -O or -OO")
    ising()
    fib()
    class_double()
    fusion()
    congruence_search()
    arithmetic()
    print("PASS | all finite checks completed | no claim of general finiteness")


if __name__ == "__main__":
    main()
