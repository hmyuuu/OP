"""Finite exact audits for PC-11329. No I/O other than deterministic stdout."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import factorial


class Discrepancy(Exception):
    pass


def check(ok, name):
    if not ok:
        raise Discrepancy(name)


def box(bounds):
    return product(*(range(n + 1) for n in bounds))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def falling(n, k):
    v = 1
    for j in range(k):
        v *= n - j
    return v


def witnesses(r, s, mutation):
    # Enumerate the upper boundary by fixing all but the final coordinate.
    out = []
    for prefix in box([s // u + 1 for u in r[:-1]]):
        gap = s - dot(prefix, r[:-1])
        last = max(0, gap // r[-1] + 1)
        if mutation == "weak-threshold" and gap >= 0 and gap % r[-1] == 0:
            last -= 1
        v = prefix + (last,)
        e = dot(v, r)
        if all(e - u <= s for x, u in zip(v, r) if x):
            out.append(v)
    if mutation == "drop-witness":
        out.pop()
    return out


def thresholds(mutation):
    total = 0
    for r in [(Q(1, 2), Q(3, 4), Q(5, 4)), (Q(1, 3), Q(1, 3), Q(2, 3))]:
        for s in (Q(1, 3), Q(1, 2), Q(1), Q(3, 2), Q(7, 4), Q(2)):
            ws = witnesses(r, s, mutation)
            for v in ws:
                check(dot(v, r) > s, "strict transfer")
            for n in box([s // u + 2 for u in r]):
                value = 0
                for v in ws:
                    term = 1
                    for x, k in zip(n, v):
                        term *= x ** k if mutation == "power" else falling(x, k)
                    value += term
                check(value >= 0 and (value >= 1) == (dot(r, n) > s),
                      "occupation support")
                total += 1
    return total


def slices(mutation):
    count = 0
    for m in range(1, 9):
        for i in range(43):
            E = Q(i, 9)
            for slope in (Q(1, 3), Q(1), Q(5, 3)):
                bound = E * slope
                allowed = [j for j in range(1, m*m + 1)
                           if Q(j, m) / slope < E]
                check(Q(len(allowed), m) <= bound, "slice count")
                for sign in (-1, 1):
                    for frac in (Q(0), Q(2, 7), Q(1)):
                        x = sign * frac * bound
                        active = [j for j in range(1, m*m + 1) if abs(x) > Q(j, m)]
                        check(set(active) <= set(allowed), "slice support")
                        delta = Q(2 if mutation == "mesh-factor" else 1, m)
                        y = sign * delta * len(active)
                        check(abs(y) <= bound and
                              (bound >= m or abs(y - x) <= Q(1, m)), "slice error")
                        count += 1
    return count


# Unnormalized bosonic occupation vectors. Creation raises with coefficient one,
# annihilation lowers with coefficient n. Their squared norms are products of n!.
def raise_mode(j):
    def act(n):
        v = list(n)
        v[j] += 1
        return {tuple(v): 1}
    return act


def lower_mode(j):
    def act(n):
        if not n[j]:
            return {}
        v = list(n)
        v[j] -= 1
        return {tuple(v): n[j]}
    return act


def linear(ops):
    def act(n):
        out = {}
        for c, op in ops:
            for v, d in op(n).items():
                out[v] = out.get(v, 0) + c*d
        return {v: d for v, d in out.items() if d}
    return act


def compose(a, b):
    def act(n):
        out = {}
        for v, c in b(n).items():
            for t, d in a(v).items():
                out[t] = out.get(t, 0) + c*d
        return {t: d for t, d in out.items() if d}
    return act


def bracket(a, b):
    return linear([(1, compose(a, b)), (-1, compose(b, a))])


def bosons(mutation):
    c = [raise_mode(i) for i in range(3)]
    a = [lower_mode(i) for i in range(3)]
    # Two equal-energy polarizations, one distinct direction at another energy.
    w = ((Q(1, 3), Q(2, 5), 0), (Q(2, 5), Q(-1, 4), 0), (0, 0, Q(3, 2)))
    D = linear([(w[i][j], compose(c[i], a[j]))
                for i, j in product(range(3), repeat=2) if w[i][j]])
    if mutation == "pair-term":
        D = linear([(1, D), (1, compose(compose(c[0], c[0]),
                                       compose(a[0], a[0])))])
    count = 0
    for i, j in product(range(3), repeat=2):
        mixed = bracket(a[i], bracket(D, c[j]))
        like = bracket(c[i], bracket(D, c[j]))
        for n in box((2, 2, 2)):
            check(not like(n), "like signs")
            check(mixed(n) == ({n: w[i][j]} if w[i][j] else {}), "mixed response")
            count += 2
        for op in a+c:
            third = bracket(op, mixed)
            for n in box((1, 1, 1)):
                check(not third(n), "third commutator")
                count += 1
    for m in range(12):
        v = (m, 0, 2)
        check(D(v).get(v, 0) - D((0, 0, 2))[(0, 0, 2)] == m * w[0][0],
              "vacuum increments")
        count += 1
    # Check (5) for a superposition using the physical occupation metric.
    vec = {(0, 0, 2): 1}
    g = (Q(3, 5), Q(4, 5), 0)
    q = dot(g, [dot(row, g) for row in w])
    grow = linear(list(zip(g, c)))
    for m in range(9):
        norm = moment = 0
        nxt = {}
        for v, x in vec.items():
            metric = factorial(v[0])*factorial(v[1])*factorial(v[2])
            norm += x*x*metric
            for t, d in D(v).items():
                mt = factorial(t[0])*factorial(t[1])*factorial(t[2])
                moment += vec.get(t, 0)*mt*d*x
            for t, d in grow(v).items():
                nxt[t] = nxt.get(t, 0)+d*x
        check(norm == 2*factorial(m) and moment == norm*(3 + m*q),
              "polarized increments")
        vec = nxt
        count += 1
    return count


def partitions(k):
    if not k:
        yield ()
        return
    for p in partitions(k - 1):
        yield p + ((k - 1,),)
        for i in range(len(p)):
            yield p[:i] + (p[i] + (k - 1,),) + p[i + 1:]


def matmul(x, y):
    return tuple(tuple(dot(row, col) for col in zip(*y)) for row in x)


def tensor(x, y):
    return tuple(tuple(a*b for a in row for b in line)
                 for row in x for line in y)


def plus(x, y):
    return tuple(tuple(a+b for a, b in zip(r, t)) for r, t in zip(x, y))


def unit(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def contact(mutation):
    # Compare full tensor matrices with the grouped product of 2x2 slot matrices.
    # Integer entries suffice. The two computations use different matrix sizes.
    values = (((1, 2), (2, -1)), ((3, 0), (0, -2)),
              ((0, 1), (1, 2)), ((2, -1), (-1, 0)))
    count = 0
    for n in (1, 2, 3):
        dim = 2**n
        zero = ((0,)*dim,)*dim
        def weight(i, t):
            return values[(i + t) % len(values)]
        actual = unit(dim)
        for k in range(1, 5):
            factor = zero
            for t in range(n):
                factor = plus(factor, tensor(tensor(unit(2**t), weight(k-1, t)),
                                             unit(2**(n-t-1))))
            actual = matmul(actual, factor)
            expect = zero
            assignments = 0
            for p in partitions(k):
                if mutation == "no-contact" and len(p) < k:
                    continue
                for slots in permutations(range(n), len(p)):
                    atoms = [unit(2)]*n
                    for block, t in zip(p, slots):
                        for i in (reversed(block) if mutation == "reverse" else block):
                            atoms[t] = matmul(atoms[t], weight(i, t))
                    term = unit(1)
                    for atom in atoms:
                        term = tensor(term, atom)
                    expect = plus(expect, term)
                    assignments += 1
            check(assignments == n**k, "assignment count")
            check(actual == expect, "matrix order")
            count += dim**2
    return count


def soft(mutation):
    # At E=1 repeat a single packet at dyadic omega, with beta=0,1,2.
    for j in range(21):
        n, omega = 2**j, Q(1, 2**j)
        mass = [n * omega**power for power in (0, 1, 2)]
        if mutation == "count-as-energy":
            mass[1] = mass[0]
        check(mass == [n, 1, omega], "soft growth")
        check(n == 1 // omega and n * omega == 1, "frequency packing")
    return 21


def angular(mutation):
    count = 0
    for n in (2, 4, 8, 16):
        for offset in range(4):
            x = [Q(1, n) for _ in range(n)]
            y = [Q((i+offset) % 5, n) for i in range(n)]
            z = [Q((i+1) % 7, n) for i in range(n)]
            s = sum(a*b*c for a, b, c in zip(x, y, z))
            if mutation == "off-cell":
                s = sum(x) * sum(y) * sum(z)
            check(s*s <= max(x)**2 * dot(y, y)*dot(z, z), "angular bound")
            count += 1
    return count


def patch_words(mutation):
    # The stable rearrangement of a word may only permute distinct patches.
    # Total words per vector of maxima are independently counted by inclusion-
    # exclusion over the requirement to use each active maximal letter.
    total = 0
    for patches, slices, length in ((2, 3, 4), (3, 2, 5)):
        letters = tuple(product(range(patches), range(1, slices+1)))
        counts = {}
        for word in product(letters, repeat=length):
            top = tuple(max((j for i, j in word if i == p), default=0)
                        for p in range(patches))
            counts[top] = counts.get(top, 0) + 1
            chosen = {i: word.index((i, h)) for i, h in enumerate(top) if h}
            before, group, after = [], [], []
            for pos, pair in enumerate(word):
                marker = chosen[pair[0]]
                dest = before if pos < marker else group if pos == marker else after
                dest.append(pos)
            order = before + group + after
            if mutation == "move-max-first":
                order = group + before + after
            for p in chosen:
                orig = [k for k in range(length) if word[k][0] == p]
                check([k for k in order if word[k][0] == p] == orig, "patch order")
            check(len(group) == len(chosen) and sum(word[k][1] for k in group)
                  == sum(top), "joint loss")
            total += 1
        for levels in box([slices]*patches):
            active = sum(u > 0 for u in levels)
            exact = sum((-1)**sum(bits) * (sum(levels)-sum(bits))**length
                        for bits in product((0, 1), repeat=active))
            check(counts.get(levels, 0) == exact <= sum(levels)**length,
                  "maxima count")
        for cutoff in range(1, patches*slices+2):
            remaining = sum(c for v, c in counts.items() if sum(v) < cutoff)
            check(remaining <= (slices+1)**patches * cutoff**length,
                  "moment bound")
    return total


def main():
    print("PC-11329 | finite exact checks | integers and rationals")
    tests = (("lowering witnesses", thresholds), ("slice bounds", slices),
             ("bosonic response", bosons), ("ordered partition entries", contact),
             ("soft scales", soft), ("angular bound", angular),
             ("patch words", patch_words))
    for label, test in tests:
        print("PASS", label, test(None))
    controls = (
        (thresholds, "weak-threshold", "strict transfer"),
        (thresholds, "drop-witness", "occupation support"),
        (thresholds, "power", "occupation support"),
        (slices, "mesh-factor", "slice error"),
        (bosons, "pair-term", "like signs"),
        (contact, "no-contact", "assignment count"),
        (contact, "reverse", "matrix order"),
        (soft, "count-as-energy", "soft growth"),
        (angular, "off-cell", "angular bound"),
        (patch_words, "move-max-first", "patch order"),
    )
    for test, mutation, reason in controls:
        try:
            test(mutation)
        except Discrepancy as exc:
            if str(exc) != reason:
                raise
            print("REJECT", mutation, "|", reason)
        else:
            raise Discrepancy("undetected mutation " + mutation)
    print("PASS", len(tests), "suites and", len(controls), "negative controls")
    print("Operator limits and QFT hypotheses require review of proof.md.")


if __name__ == "__main__":
    main()
