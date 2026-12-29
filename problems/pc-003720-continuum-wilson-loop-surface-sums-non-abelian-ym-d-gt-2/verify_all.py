"""Exact finite checks for the area and topology obstruction. No external data."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial as fac, prod


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def equal(actual, expected, name):
    check(actual == expected, name + " mismatch")


memo = lru_cache(None)


def shapes(m, n, cap=None):
    """Unpadded partitions with at most n rows."""
    if not m:
        yield ()
    elif n:
        for k in range(min(cap or m, m), (m - 1) // n, -1):
            for tail in shapes(m - k, n - 1, k):
                yield (k,) + tail


@memo
def shape_data(n, lam):
    hook = content = scaled = 1
    for i, width in enumerate(lam):
        for j in range(width):
            hook *= width - j + sum(x > j for x in lam[i + 1:])
            content *= n + j - i
            scaled *= 1 + n * (j - i)
    m = sum(lam)
    check(fac(m) % hook == content % hook == 0, "integral dimensions")
    return fac(m) // hook, content // hook, Q(scaled, content * n**m)


@memo
def cycle_data(n, m):
    rows = [shape_data(n, lam) for lam in shapes(m, n)]
    equal(sum(f * d for f, d, _ in rows), n**m, "tensor dimension")
    return sum(f*f*r for f, _, r in rows), sum(f*f for f, _, _ in rows)


def H(n, m):
    return cycle_data(n, m)[0]


@memo
def ctype(p):
    seen, parts = set(), []
    for i in range(len(p)):
        if i not in seen:
            count = 0
            while i not in seen:
                seen.add(i)
                count += 1
                i = p[i]
            parts.append(count)
    return tuple(sorted(parts, reverse=True))


def relative(p, q):
    inv = [0] * len(p)
    for i, x in enumerate(p):
        inv[x] = i
    return tuple(inv[x] for x in q)


@memo
def power_coefficient(powers, targets):
    # Coefficient in a product of power sums. The cycles are distinguishable.
    if min(targets, default=0) < 0:
        return 0
    if not powers:
        return int(not any(targets))
    return sum(power_coefficient(powers[1:], targets[:i] + (x-powers[0],)
                                 + targets[i+1:]) for i, x in enumerate(targets))


@memo
def character(lam, typ):
    # Frobenius alternant coefficient, independent of the hook-content evaluation.
    total = 0
    for p in permutations(range(len(lam))):
        sign = (-1)**(len(p) - len(ctype(p)))
        targets = tuple(x - i + p[i] for i, x in enumerate(lam))
        total += sign * power_coefficient(typ, targets)
    return total


@memo
def G(n, typ):
    answer = Q(0)
    for lam in shapes(sum(typ), n):
        f, d, _ = shape_data(n, lam)
        ch = character(lam, typ)
        check(abs(ch) <= n**len(typ), "character bound")
        answer += Q(f*f*ch, d)
    return answer


def check_gram():
    # Central convolution can be checked at one representative per cycle type.
    cases = 0
    for n in (2, 3, 4):
        for m in range(7):
            perms = list(permutations(range(m)))
            reps = {ctype(p): p for p in perms}
            gram = {u: n**len(u) for u in reps}
            w = {u: G(n, u)/fac(m)**2 for u in reps}

            def convolve(a, b):
                return {u: sum(a[ctype(p)]*b[ctype(relative(p, r))] for p in perms)
                        for u, r in reps.items()}

            projection = convolve(gram, w)
            equal(convolve(projection, gram), gram, "Gram W Gram")
            equal(convolve(projection, w), w, "W Gram W")
            equal(projection[(1,)*m]*fac(m), cycle_data(n, m)[1], "projector rank")
            val = sum(G(n, ctype(p))/n**len(ctype(p)) for p in perms)/fac(m)
            equal(val, H(n, m), "cycle transform")
            check(sum(abs(G(n, ctype(p))) for p in perms)
                  <= fac(m)*cycle_data(n, m)[1], "absolute moment")
            for lam in shapes(m, n):
                equal(character(lam, (1,)*m), shape_data(n, lam)[0], "dimension")
            cases += len(reps)
    print("PASS  Gram pseudoinverse, rank and cycle transform |", cases, "class checks")


def check_signs():
    for n in (2, 3, 4):
        equal((H(n, 0), H(n, 1), H(n, 2)), (1, Q(1, n*n), 0), "small orders")
        for m in range(3, 33):
            hm, qm = cycle_data(n, m)
            check(abs(hm) <= qm <= n**(2*m), "edge envelope")
            if n == 2:
                equal(qm, Q(comb(2*m, m), m+1), "two-row Catalan")
                check(hm < 0, "rank two sign")
        start = {2: 3, 3: 11, 4: 26}[n]
        eta = (-1)**(n*(n-1)//2)
        check(all(eta*H(n, m) > 0 for m in range(start, 33)), "finite sign sample")
        if n > 2:
            check(eta*H(n, start-1) < 0, "transition sample")
        print("PASS  N =", n, "| H(3) =", H(n, 3), "| sign", eta, "on", start, ".. 32")


def multinomial(a):
    return fac(sum(a)) // prod(fac(x) for x in a)


def check_entropy():
    count = 0
    for m in range(2, 27):
        for a in shapes(m, m):
            s, j = m-a[0], len(a)-1
            if not s:
                continue
            mass = multinomial(a)
            check(mass >= 2**s and mass >= fac(j), "block entropy")
            # Stronger intermediate bound in the proof of (20), with no e.
            check(mass >= comb(m, s)*fac(s)//fac(s-j+1), "minority blocks")
            check(comb(m, s)*s**s >= m**s, "binomial bound")
            count += 1
    print("PASS  Multinomial restrictions |", count, "nonconstant profiles")


class Components:
    def __init__(self, size):
        self.parent = list(range(size))
        self.count = size

    def root(self, x):
        while self.parent[x] != x:
            x = self.parent[x]
        return x

    def join(self, x, y):
        x, y = self.root(x), self.root(y)
        if x != y:
            self.parent[x] = y
            self.count -= 1


def reverse(word):
    return tuple(-x for x in reversed(word))


def edges(words):
    # A word corner is indexed by the outgoing side. Store both lattice ends.
    out, offset = defaultdict(lambda: ([], [])), 0
    for i, word in enumerate(words):
        for j, x in enumerate(word):
            u, v = offset+j, offset+(j+1) % len(word)
            out[abs(x)][int(x < 0)].append((i, u, v) if x > 0 else (i, v, u))
        offset += len(word)
    check(all(len(p) == len(q) for p, q in out.values()), "balance")
    return list(out.values())


def options(n, pos, neg):
    m = len(pos)
    for left, right in product(permutations(range(m)), repeat=2):
        typ = ctype(relative(left, right))
        pairs = []
        for end, match in enumerate((left, right), 1):
            for x, y in enumerate(match):
                a, b = pos[x], neg[y]
                pairs.append((a[0], b[0], a[end], b[end]))
        yield pairs, len(typ), G(n, typ)/fac(m)**2


def enumerate_maps(n, words):
    # Direct corner identification and independent connectivity on word nodes.
    k, length = len(words)-1, len(words[0])
    layers = [list(options(n, p, q)) for p, q in edges(words)]
    masses, raw = defaultdict(Q), Q(0)
    for choice in product(*layers):
        vertices = Components(sum(map(len, words)))
        graph = Components(len(words))
        blue, w = 0, Q(1)
        for pairs, cycles, factor in choice:
            blue += cycles
            w *= factor
            for i, j, u, v in pairs:
                vertices.join(u, v)
                graph.join(i, j)
        d = vertices.count + blue
        chi = d - 3*k - length
        twice_genus = 2*graph.count - 1 - chi
        check(twice_genus >= 0 and not twice_genus % 2, "Euler parity and genus")
        w *= n**vertices.count
        raw += abs(w)
        masses[graph.count, d] += w
    return masses, raw, prod(map(len, layers))


@memo
def restricted(n, blocks):
    perms, start = [], 0
    for size in blocks:
        perms.append(list(permutations(range(start, start+size))))
        start += size
    total = Q(0)
    for parts in product(*perms):
        typ = ctype(sum(parts, ()))
        total += G(n, typ)/n**len(typ)
    return total/prod(fac(b) for b in blocks)


def partitions(k, colors=(0,)):
    if len(colors) == k:
        yield colors
    else:
        for c in range(max(colors)+2):
            yield from partitions(k, colors+(c,))


def connected_formula(n, words, power=2, alternating=True):
    # Unordered color classes turn (-1)^(h-1)/h into the partition coefficient.
    local = edges(words)
    total = Q(0)
    for cols in partitions(len(words)):
        h = max(cols)+1
        val = fac(h-1) * ((-1)**(h-1) if alternating else 1)
        for pos, neg in local:
            a = Counter(cols[i] for i, _, _ in pos)
            if a != Counter(cols[i] for i, _, _ in neg):
                break
            sizes = tuple(sorted(a.values()))
            val *= restricted(n, sizes)/multinomial(sizes)**power
        else:
            total += val
    return total


def test_value(masses, n, connected=False, shift=0):
    return sum(w/n**(d+shift) for (q, d), w in masses.items() if not connected or q == 1)


def check_maps():
    # Three distinct square petals around one common edge, each with private edges.
    a, b, c = (1, 2, 3, 4), (1, 5, 6, 7), (1, 8, 9, 10)
    # A rectangle made of a and reverse(b) along the shared edge.
    rect = (2, 3, 4, -7, -6, -5)
    samples = [
        ("disk", (a, reverse(a)), 1),
        ("rectangle", (rect, reverse(a), b), None),
        ("double", (a, reverse(a), a, reverse(a)), 2),
        ("three petals", (a, reverse(a), b, reverse(b), c, reverse(c)), 1),
        ("overlap", (a, reverse(a), a, reverse(a), b, reverse(b)), 2),
    ]
    fixtures = {}
    for n in (2, 3):
        for name, words, moment in samples:
            masses, raw, count = enumerate_maps(n, words)
            # The rectangle gives integral Tr(XY*) Tr(X*) Tr(Y) = 1/N.
            expected = Q(1, n) if name == "rectangle" else Q(moment)
            equal(sum(masses.values()), expected, "independent Haar moment")
            full = prod(H(n, len(p)) for p, _ in edges(words))
            conn = connected_formula(n, words)
            equal(test_value(masses, n), full, "all surfaces")
            equal(test_value(masses, n, True), conn, "connected surfaces")
            grouped = defaultdict(Q)
            for (_, d), w in masses.items():
                grouped[d] += w
            check(raw >= sum(map(abs, grouped.values())) >= abs(full), "variation order")
            fixtures[n, name] = words, masses, full, conn
            print("PASS  N =", n, "|", name, "| maps", count, "| connected test", conn)
    return fixtures


def check_anchor():
    # A row of five squares with the loop on the first one. N=2 and M=3.
    low = (0, 0, 1, 2, 0)
    p, t = len(low), 100
    weights = {}
    for mask in range(1 << p):
        counts = [x + (0 if mask & (1 << i) else 6) for i, x in enumerate(low)]
        orders = [x + (i == 0) for i, x in enumerate(counts)]
        edge_orders = orders*2 + [orders[0], orders[-1]]
        edge_orders += [x+y for x, y in zip(orders, orders[1:])]
        den = prod(fac(x)*fac(y) for x, y in zip(counts, orders))
        weights[mask] = Q(t**(2*sum(counts)+1), den)*prod(H(2, m) for m in edge_orders)
    check(weights[0] > 0 and min(weights.values()) < 0 and 0 in weights.values(),
          "anchor must include both signs and zero")
    w = {r: v/weights[0] for r, v in weights.items()}
    # For maximum degree 2 the geometric ratio in Section 4 is 32*epsilon.
    eps = Q(1, 128)
    check(32*eps/(1-32*eps) <= Q(1, 2), "tree sum")
    sums = {}
    for u in w:
        check(abs(w[u]) <= eps**bin(u).count("1"), "activity bound")
        for v in w:
            if not v & (u | (u >> 1) | (u << 1)):
                equal(w[u | v], w[u]*w[v], "component factorization")
        sums[u] = sum(w[r] for r in w if r & u == r)
        for j in range(p):
            if (1 << j) & u:
                ratio = sums[u]/sums[u ^ (1 << j)]
                check(Q(1, 2) <= ratio <= Q(3, 2), "anchor recursion")
    print("PASS  Signed anchor | 32 sublists and 80 deletion ratios")


def check_negative(fixtures):
    # A control passes only when the same equality predicate rejects its mutation.
    # Evaluate both values outside the exception handler.
    rejected = []

    def reject(name, wrong, target):
        try:
            equal(wrong, target, name)
        except AssertionError as err:
            equal(str(err), name + " mismatch", "control failure reason")
            rejected.append(name)
            print("REJECT", name)
        else:
            raise AssertionError("negative control escaped: " + name)

    reject("full rank at N=2, m=3", fac(3), cycle_data(2, 3)[1])
    reject("remove a factorial from G", G(2, (1, 1))/fac(2), Q(1, 3))
    reject("replace signed edge weights by magnitudes",
           sum(abs(G(2, ctype(p)))/2**len(ctype(p)) for p in permutations(range(2)))/2,
           H(2, 2))
    _, disk, disk_test, _ = fixtures[2, "disk"]
    reject("forget the boundary puncture", test_value(disk, 2, shift=1), disk_test)
    words, masses, full, conn = fixtures[2, "double"]
    reject("retain only one endpoint constraint", connected_formula(2, words, 1),
           test_value(masses, 2, True))
    reject("drop partition signs", connected_formula(2, words, alternating=False), conn)
    reject("keep vacuum components", full, conn)
    words, triple, triple_test, _ = fixtures[2, "three petals"]
    without_blue = prod(sum(G(2, ctype(p)) for p in permutations(range(len(pos))))
                        / fac(len(pos)) for pos, _ in edges(words))
    reject("delete blue-face fugacity", without_blue, triple_test)
    reject("use the unweighted trace moment for the test", sum(triple.values()),
           test_value(triple, 2))
    check(len(rejected) >= 5, "insufficient negative controls")
    print("PASS ", len(rejected), "of", len(rejected), "negative controls rejected")


def main():
    print("PC-3720 | exact finite checks | integers and rational numbers")
    check_gram()
    check_signs()
    check_entropy()
    check_anchor()
    fixtures = check_maps()
    check_negative(fixtures)
    print("PASS  All finite checks. Asymptotic estimates are proved in proof.md.")


if __name__ == "__main__":
    main()
