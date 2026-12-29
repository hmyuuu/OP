"""Exact finite checks for PC-6397. Uses no inputs, files, randomness or network."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import factorial, isqrt, prod


class Rejected(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


def prime(p):
    return p > 1 and all(p % i for i in range(2, isqrt(p) + 1))


def quotient(a, b):
    q, r = divmod(a, b)
    require(r == 0, "inexact division")
    return q


EDGES = ("AB", "AC", "AD", "BC", "BD", "CD")
PRIMES = (101, 103, 107, 109, 113, 127)


def geometry(smooth, labels=PRIMES, twist=F(1, 3)):
    edges = EDGES if smooth else EDGES[:-1]
    labels = labels[:len(edges)]
    require(len(set(labels)) == len(edges), "cuff labels")
    require(all(prime(p) and p > 100 for p in labels), "prime support")
    ratios = [F(p, 100) for p in labels]
    require(all((a + 1/a).denominator > 1 for a in ratios), "trace")
    delta = max(ratios) - 1
    k = 2*delta*(1+delta)**2
    require(0 < delta < 1 and k < 1, "commutator contraction")
    require(2*twist % 1 != 0, "reflection compatibility")
    incident = {v: tuple(e for e in edges if v in e) for v in "ABCD"}
    require(len(set(incident.values())) == 4, "vertex separation")
    require(all(len(incident[v]) == 3 for v in "AB"), "ordinary pants")
    cones = sum(3 - len(x) for x in incident.values())
    genus = 1 + len(edges) - 4
    area_unit = genus - 1 + F(3*cones, 7)
    require((genus, cones, area_unit) == ((3, 0, 2) if smooth else (2, 2, F(13, 7))),
            "base area")
    return delta, k, area_unit


def cycle_type(perm):
    size = len(perm)
    seen = set()
    cycles = []
    for x in range(size):
        if x in seen:
            continue
        y = x
        j = 0
        while y not in seen:
            seen.add(y)
            y = perm[y]
            j += 1
        require(y == x, "permutation")
        cycles.append(j)
    return tuple(sorted(cycles, reverse=True))


def compose(a, b):
    return tuple(a[x] for x in b)


def monodromy(p, step=-1):
    require(p >= 11 and prime(p), "prime degree")
    identity = tuple(range(p))
    shift = tuple((i+1) % p for i in identity)
    inverse = tuple((i-1) % p for i in identity)
    swap = (1, 0) + identity[2:]
    # The shift and transposition generate via the connected cycle of edges.
    edges = set()
    for _ in identity:
        edges.add(tuple(i for i in identity if swap[i] != i))
        swap = compose(shift, compose(swap, inverse))
    require(all((i, i+1) in edges for i in range(p-1)), "adjacent swaps")
    cone = tuple((i+1) % 7 for i in range(7)) + identity[7:]
    other = tuple((i+step) % 7 for i in range(7)) + identity[7:]
    require(compose(cone, other) == identity, "cone relation")
    powers = []
    val = identity
    for _ in range(6):
        val = compose(val, cone)
        powers.append(cycle_type(val))
    require(compose(val, cone) == identity and all(t[0] == 7 for t in powers),
            "cone order")
    hist = Counter(cycle_type(tuple((a*x+b) % p for x in identity))
                   for a in range(1, p) for b in identity)
    require(all(t not in hist for t in powers), "cone avoidance")
    require(hist[(p-1, 1)] > 0, "one fixed point cycle")
    return hist


def partitions(n, cap):
    if not n:
        yield ()
    for a in range(min(n, cap), 0, -1):
        for tail in partitions(n-a, a):
            yield (a,) + tail


@lru_cache(maxsize=None)
def character(beta, cycles):
    """Frobenius coefficient by removing a power sum and sorting exponents."""
    if not cycles:
        require(beta == tuple(reversed(range(len(beta)))), "alternant base")
        return 1
    total = 0
    for i, b in enumerate(beta):
        c = b - cycles[0]
        if c < 0:
            break
        if c in beta:
            continue
        j = i
        while j+1 < len(beta) and beta[j+1] > c:
            j += 1
        child = beta[:i] + beta[i+1:j+1] + (c,) + beta[j+1:]
        total += (-1)**(j-i) * character(child, cycles[1:])
    return total


def hook_degree(shape):
    hooks = (length-j+sum(b > j for b in shape[i+1:])
             for i, length in enumerate(shape) for j in range(length))
    return quotient(factorial(sum(shape)), prod(hooks))


def centralizer(cycles):
    return prod(d**m * factorial(m) for d, m in Counter(cycles).items())


def involutions(p):
    a = b = 1
    for i in range(2, p+1):
        a, b = b, b + (i-1)*a
    # Cross-check by choosing the disjoint transpositions.
    require(b == sum(quotient(factorial(p), 2**j*factorial(j)*factorial(p-2*j))
                     for j in range(p//2+1)), "involutions")
    return b


def symmetric(p, mutate=""):
    hist = monodromy(p)
    if mutate == "classes":
        hist[(p,)] -= 1
        hist[(1,)*p] += 1
    order = p*(p-1)
    n = factorial(p-2)
    require(sum(hist.values()) == order and hist[(1,)*p] == 1, "class counts")
    columns = {t: [] for t in sorted(hist)}
    packets = Counter()
    rank = 0
    for shape in partitions(p, p):
        beta = tuple(x+p-1-i for i, x in enumerate(shape + (0,)*(p-len(shape))))
        for t, col in columns.items():
            val = character(beta, t)
            if mutate == "sign" and shape == (1,)*p and t == (p-1, 1):
                val = -val
            col.append(val)
        d = columns[(1,)*p][-1]
        require(d == hook_degree(shape), "hook dimensions")
    for t, c in columns.items():
        for u, b in columns.items():
            require(sum(x*y for x, y in zip(c, b)) == (centralizer(t) if t == u else 0),
                    "column orthogonality")
    dims = columns[(1,)*p]
    for i, d in enumerate(dims):
        m = quotient(sum(count*columns[t][i] for t, count in hist.items()), order)
        require(m >= 0, "invariant multiplicities")
        rank += m*m
        if m:
            packets[m] += d
    require(sum(dims) == involutions(p), "real degrees")
    require(rank*order**2 == sum(v*v*centralizer(t) for t, v in hist.items()),
            "double cosets")
    require(sum(packets.values()) <= involutions(p) < n, "nontrivial bound")
    character.cache_clear()
    return n, rank, packets


def field729(coeff=(2, 0, 0, 0, 0, 1)):
    """F_3[X]/(X^6+X^5+2). Vectors are stored low coefficient first."""
    one = (1, 0, 0, 0, 0, 0)
    a = one
    powers = []
    for _ in range(728):
        powers.append(a)
        a = tuple((x-a[-1]*y) % 3 for x, y in zip((0,)+a[:-1], coeff))
    require(a == one and set(powers) == set(product(range(3), repeat=6)) - {(0,)*6},
            "primitive polynomial")
    return powers


def affine729(remove_sign=False):
    powers = field729()
    # An affine map g=(a,b) normalizes translations by F_3 precisely
    # when a is in F_3*. Conjugation of -x gives -x+2b.
    t = {(i, 0, 0, 0, 0, 0) for i in range(3)}
    shifts = list(product(range(3), repeat=6))
    normalizer = [(a, b) for a in powers if a in t for b in shifts
                  if remove_sign or tuple(2*x % 3 for x in b) in t]
    require(len(normalizer) == (3 if remove_sign else 6), "normalizer")
    require(728 % 7 == 0 and all(powers[(104*j) % 728] not in t for j in range(1, 7))
            and powers[104*7 % 728] == powers[0], "scalar inertia")
    # Enumerate the H orbits, including b -> -b, on the field.
    orbits = {frozenset(((s*b[0]+u) % 3,) + tuple(s*x % 3 for x in b[1:])
                        for s in (1, -1) for u in range(3)) for b in shifts}
    m = len(orbits)-1
    require(Counter(map(len, orbits)) == {3: 1, 6: 121}, "field orbits")
    # Linear characters trivial on -1, grouped into inversion orbits.
    chars = set(range(0, 728, 2))
    pairs = {frozenset((i, (-i) % 728)) for i in chars}
    packets = Counter(map(len, pairs))
    packets[m] += 728
    # Burnside on H x H acting on G. Nonzero translations have
    # centralizer 729, slope -1 has centralizer 728.
    rank = quotient(729*728 + 4*729 + 9*728, 36)
    require(rank == len(chars) + m*m, "affine rank")
    return 729*728//6, rank, packets


def affine7(break_pair=False):
    group = [tuple((a*x+b) % 7 for x in range(7)) for a in (1, 2, 4) for b in range(7)]
    require(len(set(group)) == 21 and all(compose(g, h) in group for g in group for h in group),
            "order 21 group")
    orbits = {frozenset((g[i], g[j]) for g in group) for i in range(7) for j in range(7)}
    require(len(orbits) == 3 and any(frozenset((j, i) for i, j in o) != o
                                     for o in orbits), "orbital transpose")
    Q = [[int((j-i) % 7 in (1, 2, 4)) for j in range(7)] for i in range(7)]
    require(all(Q[g[i]][g[j]] == Q[i][j] for g in group
                for i in range(7) for j in range(7)), "sheet intertwiner")
    S = [[Q[i][j]-Q[j][i] for j in range(7)] for i in range(7)]
    require(all(sum(a*b for a, b in zip(S[i], S[j])) == 7*(i == j)-1
                for i in range(7) for j in range(7)), "skew Gram matrix")
    # The centralizer of the action on seven letters is the deck group.
    require(sum(all(compose(g, f) == compose(f, g) for g in group)
                for f in permutations(range(7))) == 1, "deck group")
    freq = {frozenset(i*a % 7 for a in (1, 2, 4)) for i in range(1, 7)}
    require(len(freq) == 2, "frequencies")
    conjugate = -1 if not break_pair else 1
    require(all(frozenset(conjugate*i % 7 for i in o) != o for o in freq),
            "complex pairing")
    return 7, len(orbits), Counter({1: 1, 2: len(next(iter(freq)))})


def report(label, data, expected):
    n, rank, weights = data
    d = sum(weights.values())
    genus = 1 + quotient(13*n, 7)
    require((n, d, max(weights)) == expected, "certificate totals")
    require(sum(s*w for s, w in weights.items()) == n, "degree")
    require(2*rank <= n+1 and 2*(d-1)**2 >= n-1, "rank bounds")
    def run(h):
        return F(sum(w*max(s-h, 0) for s, w in weights.items()), n)
    require(run(0) == 1 and run(1) == F(n-d, n) and run(max(weights)) == 0, "runs")
    print(f"{label}: n={n} g={genus} rank={rank} D={d} max_s={max(weights)}")
    print(f"  Z1>={run(1)} Z2>={run(2)} Z10>={run(10)} (liminf)")


def window_test(exclude_right=False):
    # Count gaps whose LEFT endpoints are in [10,20], keeping both ties
    # and the successor of the last level. The packets may share a level.
    records = [(9, 4), (10, 2), (10, 3), (14, 1), (20, 3), (23, 7)]
    values = [v for v, m in records for _ in range(m)]
    indices = [i for i, v in enumerate(values) if 10 <= v <= (19 if exclude_right else 20)]
    require(len(indices) == 9 and sum(values[i+1] > values[i] for i in indices) == 3,
            "inclusive window")
    for h in range(1, 6):
        count = sum(values[i+h] == values[i] for i in indices)
        lower = sum(max(m-h, 0) for v, m in records if 10 <= v <= 20)
        require(count == max(5-h, 0)+max(3-h, 0) and count >= lower, "merged packets")


def main():
    print("PC-6397 | finite certificates | exact arithmetic")
    for smooth in (False, True):
        delta, k, area = geometry(smooth)
        print(f"{'genus 3' if smooth else 'orbifold'}: delta={delta} contraction={k} area/(4pi)={area}")
    window_test()
    print("Inclusive endpoints, exterior successor and merged packets: PASS")
    report("order 21", affine7(), (7, 4, 2))
    print("  skew Gram matrix = 7I-J, matrix_rank=6")
    report("affine 729", affine729(), (88452, 911, 121))
    require((involutions(11), involutions(12)) == (35696, 140152), "induction bases")
    for p, cert in [(11, (362880, 35542, 21)), (13, (39916800, 568282, 136)),
                    (17, (1307674368000, 211798920, 17911)),
                    (19, (355687428096000, 4809700946, 189126)),
                    (23, (51090942171709440000, 3257843881888, 56407428))]:
        report(f"S_{p}", symmetric(p), cert)
    controls = [
        ("repeat a cuff", "cuff labels", lambda: geometry(False, (101,)+PRIMES[:4])),
        ("half twist", "reflection compatibility", lambda: geometry(True, twist=F(1, 2))),
        ("long cuff", "commutator contraction", lambda: geometry(True, PRIMES[:5]+(157,))),
        ("wrong cone inverse", "cone relation", lambda: monodromy(11, 1)),
        ("ignore conjugation", "complex pairing", lambda: affine7(True)),
        ("reducible polynomial", "primitive polynomial", lambda: field729((0,)*6)),
        ("drop minus identity", "normalizer", lambda: affine729(True)),
        ("miscopy class size", "class counts", lambda: symmetric(11, "classes")),
        ("flip sign character", "column orthogonality", lambda: symmetric(11, "sign")),
        ("omit upper endpoint", "inclusive window", lambda: window_test(True)),
    ]
    for name, reason, test in controls:
        try:
            test()
        except Rejected as exc:
            require(str(exc) == reason, f"unexpected rejection of {name}")
            print(f"REJECT {name} ({reason})")
        else:
            raise RuntimeError("negative control survived: " + name)
    print(f"PASS | {len(controls)}/{len(controls)} mutations rejected | analytic arguments in proof.md")


if __name__ == "__main__":
    main()
