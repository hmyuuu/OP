"""Exact finite checks for the 43-state question. No network or dependencies."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations
from math import prod


class Invalid(ValueError):
    pass


def check(condition, reason):
    if not condition:
        raise Invalid(reason)


def divide(f, g):
    """Long division over Z for a monic divisor, ascending powers."""
    r = list(f)
    q = [0] * max(0, len(f) - len(g) + 1)
    for i in reversed(range(len(q))):
        q[i] = r[i + len(g) - 1]
        if q[i]:
            for j, c in enumerate(g):
                r[i+j] -= q[i] * c
    return tuple(q), tuple(r[:len(g)-1])


@lru_cache(None)
def phi(m):
    f = (-1,) + (0,) * (m-1) + (1,)
    for k in range(1, m):
        if m % k == 0:
            f, r = divide(f, phi(k))
            check(not any(r), "cyclotomic division")
    return f


def vanishes(m, exponents, constant=0):
    f = [0] * m
    for e in exponents:
        f[e % m] += 1
    f[0] -= constant
    return not any(divide(f, phi(m))[1])


def cyclic(m, marks):
    return [tuple(j*x % m for x in marks) for j in range(m)]


def moment_test(d, m, rows):
    """Each row lists integer exponents of one primitive m-th root."""
    n = len(rows)
    check(n > 0 and all(len(r) == d for r in rows), "shape")
    check(len({tuple((x-r[0]) % m for x in r) for r in rows}) == n,
          "projective repetition")
    for i, j, k, l in product(range(d), repeat=4):
        balanced = sorted((i, j)) == sorted((k, l))
        exps = (r[i]+r[j]-r[k]-r[l] for r in rows)
        check(vanishes(m, exps, n * balanced), "moment")


def overlaps(d, m, rows, target):
    for a, b in combinations(rows, 2):
        t = [x-y for x, y in zip(a, b)]
        check(vanishes(m, (x-y for x in t for y in t), target),
              "pair overlap")
    check(target == d-1, "overlap constant")


def rank_test(d, size, weight, overlap):
    """Formal Laurent monomials. Character differences encode all moments."""
    def diff(a, b):
        return tuple(x-y for x, y in zip(a, b))
    e = [tuple(int(i == j) for j in range(d)) for i in range(d)]
    chars = {diff(a, b) for a, b in product(e, repeat=2)}
    check(len(chars) == size, "character count")
    check(size*weight == 1, "square row normalization")
    frequencies = {diff(a, b) for a, b in product(chars, repeat=2)}
    moments = {tuple(i+j-k-l for i, j, k, l in zip(a, b, c, f))
               for a, b, c, f in product(e, repeat=4)}
    check(frequencies == moments, "moment coverage")
    # |sum z_i|^2 - overlap equals the sum of the distinct characters.
    expansion = Counter(diff(a, b) for a, b in product(e, repeat=2))
    expansion[(0,)*d] -= overlap
    check(expansion == Counter(chars), "overlap identity")
    check(Q(size-d, d*(size-1)) == Q(overlap, d*d), "Welch equality")
    return len(moments)


def haar_test(d, mass, basis_weight):
    """Check the full two-copy Haar tensor after adding the basis rays."""
    check(mass + d*basis_weight == 1, "total mass")
    for i, j, k, l in product(range(d), repeat=4):
        torus = int(sorted((i, j)) == sorted((k, l)))
        value = mass*torus/(d*d) + basis_weight*(i == j == k == l)
        haar = Q(int(i == k and j == l) + int(i == l and j == k),
                 d*(d+1))
        check(value == haar, "Haar tensor")


def enumerate_sets(moduli, d=7):
    """Count Sidon subsets containing zero, by cardinality, in a product group."""
    points = list(product(*(range(n) for n in moduli)))
    index = {v: i for i, v in enumerate(points)}

    def bit(a, b):
        delta = tuple((x-y) % n for x, y, n in zip(a, b, moduli))
        return 1 << index[delta]

    masks = [[bit(a, b) | bit(b, a) for b in points] for a in points]
    counts = [0]*d

    def visit(prefix, used):
        k = len(prefix)
        counts[k-1] += 1
        if k == d:
            return
        for b in range(prefix[-1]+1, len(points)):
            new = used
            for a in prefix:
                new |= masks[b][a]
            # All k(k+1) directed differences must occupy distinct bits.
            # A collision survives every extension, so pruning is exact.
            if new.bit_count() == k*(k+1):
                visit(prefix+(b,), new)

    visit((0,), 0)
    return tuple(counts)


def groups(m):
    """Invariant factors in divisibility order, omitting trivial factors."""
    yield (m,)
    for a in range(2, m):
        if m % a == 0:
            for rest in groups(m//a):
                if rest[0] % a == 0:
                    yield (a,) + rest


def group_test():
    # A common translation sends a mark to 0 without changing differences.
    for m in range(43, 48):
        for g in groups(m):
            check(prod(g) == m, "group order")
            counts = enumerate_sets(g)
            check(counts[-1] == 0, "unexpected group witness")
            print("  group", g, "sizes 1..7:", counts)
    counts = enumerate_sets((48,))
    check(counts[-1] == 56, "positive enumeration control")
    print("  group (48,) sizes 1..7:", counts)
    # Independent, direct difference test on small reference instances.
    for m in (7, 13, 16):
        for d in (3, 4):
            direct = 0
            for rest in combinations(range(1, m), d-1):
                marks = (0,) + rest
                delta = {(i-j) % m for i in marks for j in marks if i != j}
                direct += len(delta) == d*(d-1)
            check(enumerate_sets((m,), d)[-1] == direct, "enumerator mismatch")


SMALL = {
    2: (0, 1),
    3: (0, 1, 3),
    4: (0, 1, 3, 9),
    5: (0, 1, 4, 14, 16),
    6: (0, 1, 3, 8, 12, 18),
}
MARKS = (0, 1, 3, 15, 20, 38, 42)


def main():
    check(phi(43) == (1,)*43 and phi(48) == (1,) + (0,)*7 + (-1,) + (0,)*7 + (1,),
          "reference polynomials")
    for d, marks in SMALL.items():
        n = d*(d-1)+1
        rows = cyclic(n, marks)
        rank_test(d, n, Q(1, n), d-1)
        moment_test(d, n, rows)
        overlaps(d, n, rows, d-1)
        print(f"PASS d={d}, N={n}: {d**4} moments and {n*(n-1)//2} overlaps")

    count = rank_test(7, 43, Q(1, 43), 6)
    print(f"PASS d=7: 43 characters, {count} frequencies, weight 1/43, overlap^2 6/49")
    haar_test(7, Q(7, 8), Q(1, 56))
    print("PASS conditional Haar completion: 2401 entries, masses 7/8 and 7 x 1/56")
    rows = cyclic(48, MARKS)
    check(len({(a-b) % 48 for a in MARKS for b in MARKS if a != b}) == 42,
          "mark differences")
    moment_test(7, 48, rows)
    quadratic = [tuple((a*x*x+b*x) % 7 for x in range(7))
                 for a, b in product(range(7), repeat=2)]
    moment_test(7, 7, quadratic)
    print("PASS 2401 moments each: 48 cyclic rays and 49 quadratic-phase rays")
    group_test()
    print("PASS minimum within finite subgroup or coset constructions: 48")

    controls = []

    def reject(label, expected, fn, *args):
        try:
            fn(*args)
        except Invalid as err:
            check(str(err) == expected, "unexpected rejection for " + label)
            controls.append(label)
            print(f"REJECT {len(controls):02d} {label} ({err})")
        else:
            raise RuntimeError("mutation passed: " + label)

    reject("omit one character", "character count", rank_test, 7, 42, Q(1, 42), 6)
    reject("uniform mass 1/42", "square row normalization", rank_test, 7, 43, Q(1, 42), 6)
    reject("wrong overlap offset", "overlap identity", rank_test, 7, 43, Q(1, 43), 7)
    reject("missing basis mass", "total mass", haar_test, 7, Q(7, 8), Q(0))
    reject("normalized 50 equal weights", "Haar tensor", haar_test, 7, Q(43, 50), Q(1, 50))
    reject("drop last ray", "moment", moment_test, 7, 48, rows[:-1])
    reject("duplicate after global rephasing", "projective repetition", moment_test,
           7, 48, rows[:-1] + [tuple(x+2 for x in rows[0])])
    reject("truncate a coordinate", "shape", moment_test, 7, 48, rows[:-1]+[rows[-1][:-1]])
    reject("one phase step", "moment", moment_test, 7, 48, [(0,)*6+(1,)]+rows[1:])
    reject("replace mark 42 by 41", "moment", moment_test, 7, 48, cyclic(48, MARKS[:-1]+(41,)))
    reject("reuse marks modulo 43", "moment", moment_test, 7, 43, cyclic(43, MARKS))
    reject("repeat a coordinate", "moment", moment_test, 7, 48, cyclic(48, MARKS[:-1]+(38,)))
    reject("impose equality overlaps on 48 rays", "pair overlap", overlaps, 7, 48, rows, 6)
    reject("replace quadratic with cubic", "moment", moment_test, 7, 7,
           [tuple((a*x**3+b*x) % 7 for x in range(7))
            for a, b in product(range(7), repeat=2)])
    check(len(controls) == 14, "control count")
    print("PASS 14/14 negative controls rejected")
    print("Unrestricted 43-ray existence remains undecided by these checks.")


if __name__ == "__main__":
    main()
