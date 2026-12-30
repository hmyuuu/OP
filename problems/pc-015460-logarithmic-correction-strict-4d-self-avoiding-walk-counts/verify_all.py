"""Finite, deterministic checks for proof.md. No file inputs or network.

Paths are tuples of signed 1-based axes. The last axis is vertical.
Every numerical check uses integers or fractions. The tests do not estimate mu.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate, product
from math import prod


def check(condition, note):
    if not condition:
        raise AssertionError(note)


def axes(d):
    return tuple(range(1, d + 1)) + tuple(range(-d, 0))


def vertices(path, d):
    x = [0] * d
    result = [tuple(x)]
    for a in path:
        x[abs(a)-1] += 1 if a > 0 else -1
        result.append(tuple(x))
    return result


def scalar(w, axis):
    return tuple(1 if a == axis else -1 if a == -axis else 0 for a in w)


def heights(word):
    return tuple(accumulate(word, initial=0))


def backward(w):
    return tuple(-a for a in reversed(w))


def reflect(w, d):
    return tuple(-a if abs(a) == d else a for a in w)


def strict(w, d):
    return all(y > 0 for y in heights(scalar(w, d))[1:])


def bridge(w, d):
    v = vertices(w, d)
    return (len(v) == len(set(v)) and
            all(0 < x[-1] <= v[-1][-1] for x in v[1:]))


def saws(d, limit):
    moves = axes(d)
    origin = (0,) * d
    seen = {origin}

    def visit(w, x):
        yield w
        if len(w) == limit:
            return
        for a in moves:
            j = abs(a)-1
            z = x[:j] + (x[j] + (1 if a > 0 else -1),) + x[j+1:]
            if z not in seen:
                seen.add(z)
                yield from visit(w + (a,), z)
                seen.remove(z)

    yield from visit((), origin)


def arm(word, direction, early=False):
    """Transform increments in outward order. A flat arm has empty record."""
    h = heights(word)
    spans, out = [], []
    i, sign = 0, 1
    while i < len(word):
        extreme = (max if sign == 1 else min)(h[i:])
        if extreme == h[i]:
            check(len(set(h[i:])) == 1, "illegal flat tail")
            out.extend(word[i:])
            break
        j = h.index(extreme, i) if early else len(h)-1-h[::-1].index(extreme)
        spans.append(abs(extreme-h[i]))
        out.extend(direction * sign * a for a in word[i:j])
        i, sign = j, -sign
    return tuple(out), tuple(spans)


def unfold(word, early=False):
    h = heights(word)
    p = h.index(min(h))
    left, l = arm(backward(word[:p]), -1, early)
    right, r = arm(word[p:], 1, early)
    return backward(left) + right, (p, l, r)


def undo_arm(word, direction, spans):
    if not spans:
        check(not any(word), "flat record on nonflat arm")
        return word
    levels = heights(word)
    out = []
    i = 0
    for k, level in enumerate(accumulate(spans)):
        j = max(t for t, value in enumerate(levels) if value == direction*level)
        check(j > i, "inverse cut order")
        out.extend(a * direction * (-1)**k for a in word[i:j])
        i = j
    check(i == len(word), "inverse tail")
    return tuple(out)


def decode(word, record):
    p, l, r = record
    return (backward(undo_arm(backward(word[:p]), -1, l)) +
            undo_arm(word[p:], 1, r))


def audit_scalar(w, early=False):
    out, rec = unfold(w, early)
    p, left, right = rec
    orig, new = heights(w), heights(out)
    check(all(0 <= x <= new[-1] for x in new), "weak span")
    check(new[-1] == sum(left + right) >= max(orig)-min(orig), "range")
    check(all(x < new[p] for x in new[:p]) and
          all(x >= new[p] for x in new[p:]), "pivot separation")
    for seq in (left, right):
        check(all(a >= b for a, b in zip(seq, seq[1:])), "partition")
        check(all(a > b for a, b in zip(seq[1:], seq[2:])), "strict tail")
    check(decode(out, rec) == w, "scalar inverse")
    return new[-1]


def test_words():
    sizes = {(): 0}
    repeat = jumps = count = 0
    for m in range(11):
        for w in product((-1, 0, 1), repeat=m):
            s = audit_scalar(w)
            sizes[w] = s
            if w:
                old = sizes[w[:-1]]
                check(s <= old+1, "overshoot")
                jumps += int(s > old+1)
                if min(heights(w)) == 0:
                    check(s <= old+1, "weak arm overshoot")
            _, (_, _, r) = unfold(w)
            repeat += int(len(r) >= 2 and r[0] == r[1])
            count += 1
    check(count == (3**11-1)//2 and repeat > 0, "scalar coverage")
    print(f"Scalar words through 10 steps: {count}, equal first spans: {repeat}, jumps above +1: {jumps}")


@lru_cache(maxsize=8192)
def coordinate(w):
    y, rec = unfold(w)
    check(decode(y, rec) == w, "coordinate inverse")
    return y, rec


def check_box(w, d):
    data = [coordinate(scalar(w, j)) for j in range(1, d+1)]
    # Each scalar map acts on the sign of a step, never on its axis.
    out = tuple(abs(a)*data[abs(a)-1][0][i] for i, a in enumerate(w))
    check(all(abs(a) == abs(b) for a, b in zip(w, out)), "axis changed")
    v = vertices(out, d)
    check(len(v) == len(set(v)), "unfolding collision")
    check(all(all(0 <= a <= b for a, b in zip(x, v[-1])) for x in v), "box")
    for j in range(d):
        check(scalar(out, j+1) == data[j][0], "coordinate interference")
    return out, v[-1]


def split_half(w, d, threshold):
    check(strict(w, d), "half-space split")
    peeled = []
    tail = w
    while tail:
        h = heights(scalar(tail, d))
        i = len(tail)-h[::-1].index(max(h))
        beta, xi = tail[:i], reflect(tail[i:], d)
        check(bridge(beta, d) and strict(xi, d), "pair geometry")
        check(max(heights(scalar(xi, d))) <= h[i], "insufficient height")
        if i <= threshold:
            # The terminal input is stored in the order xi, beta.
            pair = (xi, beta)
            tail = pair[1] + reflect(pair[0], d)
            break
        peeled.append(beta)
        tail = xi
    check(len(peeled)*(threshold+1) <= len(w), "peel bound")
    for b in reversed(peeled):
        tail = b + reflect(tail, d)
    check(tail == w, "peel inverse")
    return len(peeled)


def test_saws(d):
    expected = {3: (1, 6, 30, 150, 726, 3534, 16926),
                4: (1, 8, 56, 392, 2696, 18584, 127160)}
    counts = [0]*7
    peeled = 0
    stopped = Counter()
    blocks = defaultdict(set)
    for w in saws(d, 6):
        counts[len(w)] += 1
        out, end = check_box(w, d)
        h = heights(scalar(w, d))
        p = h.index(min(h))
        left, right = backward(w[:p]), (d,) + w[p:]
        check(strict(left, d) and strict(right, d), "first minimum")
        check(backward(left)+right[1:] == w, "split inverse")
        if strict(w, d):
            for threshold in (1, 3):
                peeled += split_half(w, d, threshold)
        # q=2. Before the stop each axis can be used at most once.
        if w and len({abs(a) for a in w[:-1]}) == len(w)-1:
            check((max(end) >= 2) == (abs(w[-1]) in set(map(abs, w[:-1]))),
                  "q=2 stop rule")
            if max(end) >= 2:
                check(max(end) == 2 and len(w) <= 2**d, "stopped bounds")
                stopped[len(w)] += 1
                blocks[len(w), end].add(out)
    check(tuple(counts) == expected[d], "strict counts")
    for j in range(1, d+1):
        distinct = (2**j)*prod(range(d-j+1, d+1))
        check(stopped[j+1] == distinct*(2*j-1), "stopped family size")
    # mu <= 2d-1 by the non-backtracking count.
    mass = sum(F(number, (2*d-1)**m) for m, number in stopped.items())
    check(mass >= 1, "stopped weight")
    family = tuple(sorted(blocks[3, (2, 1) + (0,)*(d-2)]))
    check(family == ((1, 2, 1), (2, 1, 1)), "sample family")
    print(f"d={d} strict counts: {counts}, peeled factors: {peeled}")
    print(f"d={d} q=2 complete stops: {sum(stopped.values())}, mass at 1/{2*d-1}: {mass}")
    return family


def cyclic_code(loop, d):
    v = vertices(loop, d)
    check(v[0] == v[-1] and len(set(v)) == len(loop), "simple return")
    a = abs(loop[0])
    h = [x[a-1] for x in v[:-1]]
    i, j = h.index(min(h)), h.index(max(h))
    rotated = loop[i:] + loop[:i]
    k = (j-i) % len(loop)
    arcs = (rotated[:k], backward(rotated[k:]))
    for arc in arcs:
        z = heights(scalar(arc, a))
        check(min(z) == 0 and max(z) == z[-1] > 0, "cycle arcs")
        check(len(set(vertices((a,)+arc, d))) == len(arc)+2, "arc prepending")
    return i, arcs


def uncycle(record):
    i, (left, right) = record
    rotated = left + backward(right)
    return rotated[-i:] + rotated[:-i]


def erase(w, d):
    records = []
    while True:
        index = {}
        for t, x in enumerate(vertices(w, d)):
            if x in index:
                i = index[x]
                records.append((i, cyclic_code(w[i:t], d)))
                w = w[:i] + w[t:]
                break
            index[x] = t
        else:
            return w, records


def reinsert(w, records, reverse=True):
    for i, cyc in (reversed(records) if reverse else records):
        w = w[:i] + uncycle(cyc) + w[i:]
    return w


def check_erasure(w, d, reverse=True, parts=None):
    v = vertices(w, d)
    excess = len(v)-len(set(v))
    out, rec = erase(w, d)
    check(bridge(out, d), "survivor")
    check(len(rec) <= excess, "too many erasures")
    check(len(out)+sum(len(uncycle(a)) for _, a in rec) == len(w), "weight")
    restored = reinsert(out, rec, reverse)
    check(restored == w, "loop inverse")
    if parts is not None:
        lengths = tuple(map(len, parts))
        bounds = tuple(accumulate(lengths, initial=0))
        check(tuple(restored[i:j] for i, j in zip(bounds, bounds[1:])) == parts,
              "joined path parsing")
    return len(rec)


def test_loops(d):
    histogram = Counter()
    for j in range(1, 8):
        for tail in product(axes(d), repeat=j-1):
            w = (d,) + tail
            y = heights(scalar(w, d))
            if min(y[1:]) > 0 and max(y) == y[-1]:
                histogram[check_erasure(w, d)] += 1
    check(max(histogram) >= 3, "multiple erasures")
    print(f"d={d} endpoint-extremal paths through 7 by loop count: {sorted(histogram.items())}")


def finish(r):
    d = len(r)
    return (d,) + tuple(i for i, count in enumerate(r, 1) for _ in range(count))


def orient(w, i, d, second, cancel=True):
    # Coordinate 1 is the largest, coordinate 2 becomes vertical
    # for a transverse pair. For i=d the largest becomes vertical.
    order = ([i, d] if i < d else [d]) + [j for j in range(1, d) if j != i]
    def move(a):
        j = order[abs(a)-1]
        sign = -1 if a < 0 else 1
        if cancel and second and j != d and j != i:
            sign *= -1
        return sign*j
    return (d,) + tuple(move(a) for a in w)


def unit_string(ks, blocks, cancel=True):
    d = len(ks)
    it = iter(blocks)
    out = ()
    for i, k in enumerate(ks, 1):
        for _ in range(k):
            out += orient(next(it), i, d, False)
            out += orient(next(it), i, d, True, cancel)
    return out


def endpoint(ks, r, s, b, offsets=True):
    y = 1 + 2*(s+1)*ks[-1] + r[-1]
    if offsets:
        y += sum(2*(b+1)*k for k in ks[:-1])
    return tuple(2*s*k+t for k, t in zip(ks[:-1], r[:-1])) + (y,)


def extract(x, s, b):
    pairs = [divmod(t, 2*s) for t in x[:-1]]
    residual = x[-1]-1-sum(2*(b+1)*k for k, _ in pairs)
    pairs.append(divmod(residual, 2*(s+1)))
    return tuple(k for k, _ in pairs), tuple(t for _, t in pairs)


def residues(q, d):
    return product(*([range(2*q)]*(d-1) + [range(2*(q+1))]))


def test_stages(d, family):
    # D=4, q=2. Enumerate all choices of independently drawn blocks.
    q, D = 2, 4
    total_endpoints = (D//q)**d*(2*q)**(d-1)*2*(q+1)
    seen = set()
    weight = F(0)
    paths = 0
    for ks in product(range(D//q), repeat=d):
        m = 2*sum(ks)
        by_string = set()
        for choices in product(family, repeat=m):
            head = unit_string(ks, choices)
            check(bridge(head, d), "unit concatenation")
            check(head not in by_string, "block parsing")
            by_string.add(head)
            check(vertices(head, d)[-1] == endpoint(ks, (0,)*(d-1)+(-1,), q, 1),
                  "pair endpoint")
        check(len(by_string) == len(family)**m, "block support")
        for r in residues(q, d):
            tail = finish(r)
            check(bridge(tail, d), "residue geometry")
            x = endpoint(ks, r, q, 1)
            check(extract(x, q, 1) == (ks, r), "division inverse")
            check(x not in seen, "endpoint uniqueness")
            seen.add(x)
            for head in by_string:
                w = head + tail
                check(bridge(w, d) and vertices(w, d)[-1] == x, "stage geometry")
                paths += 1
            weight += F(len(by_string), len(family)**m * total_endpoints)
    check(weight == 1 and len(seen) == total_endpoints >= D**d, "endpoint law")
    # Exercise cancellation when several non-target transverse spans are nonzero.
    dense = (tuple(range(2, d+1)) + (1, 1), (1,) + tuple(range(2, d+1)) + (1,))
    for w in dense:
        out, v = check_box(w, d)
        check(out == w and v == (2,) + (1,)*(d-1), "dense block")
    for i in range(d):
        ks = tuple(int(j == i) for j in range(d))
        for pair in product(dense, repeat=2):
            w = unit_string(ks, pair) + (d,)
            check(bridge(w, d) and vertices(w, d)[-1] == endpoint(ks, (0,)*d, 2, 1),
                  "dense cancellation")
    print(f"d={d} D=4 q=2 stage paths: {paths}, endpoints: {len(seen)}, mass: {weight}")


def seed_grid(d, D, randomize=True):
    seeds = [finish(t if randomize else (0,)*d)
             for t in product(range(D), repeat=d)]
    check(all(bridge(u, d) and len(u) <= d*D for u in seeds), "seed geometry")
    check(len({vertices(u, d)[-1] for u in seeds}) == D**d, "initial grid")
    return seeds


def test_contacts(d):
    # Full small product law for U and W_0, D_0=2, q_0=1. A tall
    # descending arm ensures both collisions and collision-free stages.
    h = 13
    xi = (d,)*h + (1,) + (-d,)*(h-1)
    beta = (d,)*h
    seeds = seed_grid(d, 2)
    stages = []
    for ks in product(range(2), repeat=d):
        a = unit_string(ks, [(1,)]*(2*sum(ks)))
        for r in residues(1, d):
            w = a + finish(r)
            check(vertices(w, d)[-1] == endpoint(ks, r, 1, 0), "stage displacement")
            stages.append(w)
    size = len(seeds)*len(stages)
    end_counts = Counter()
    contacts = [0, 0, 0]
    good = 0
    for w in stages:
        hits = 0
        for u in seeds:
            p = xi + u + w + beta
            v = vertices(p, d)
            check(min(z[-1] for z in v[1:]) > 0 and
                  v[-1][-1] == max(z[-1] for z in v), "extremal levels")
            # Reconstruct the tuple after loop erasure from the stage lengths.
            loops = check_erasure(p, d, parts=(xi, u, w, beta))
            seen = set(v[:len(xi)+1])
            i = len(xi)
            local = []
            for a in (u, w, beta):
                local.append(sum(z in seen for z in v[i+1:i+len(a)+1]))
                i += len(a)
            check(sum(local) == len(v)-len(set(v)) >= loops, "excess accounting")
            for j, c in enumerate(local):
                contacts[j] += c
            hits += local[1]
            good += int(sum(local) <= 2*d)
            end_counts[v[len(xi)+len(u)+len(w)]] += 1
        check(hits <= (len(xi)+1)*len(w), "conditional collision sum")
    check(max(end_counts.values()) <= len(seeds), "convolution bound")
    check(contacts[2] <= max(end_counts.values())*(len(xi)+1)*len(beta), "last collision")
    check(all(contacts) and good >= size//2, "collision coverage")
    means = ", ".join(str(F(t, size)) for t in contacts)
    print(f"d={d} joined paths: {size}, mean contacts (seed, stage, final): {means}")
    # Condition on a fixed path in a further stage, D_1=4 and q_1=2.
    # Sum against the exact accumulated law of the earlier displacements.
    ks = (1,)*d
    a = unit_string(ks, [(1, 2, 1), (2, 1, 1)]*d)
    nxt = a + finish((0,)*d)
    check(bridge(nxt, d), "second stage")
    prev = vertices(xi, d)
    hits = sum(end_counts[tuple(x-y for x, y in zip(z, b))]
               for z in prev for b in vertices(nxt, d)[1:])
    check(0 < hits <= len(prev)*len(nxt)*len(seeds), "second conditional sum")
    print(f"d={d} fixed second stage, conditional mean contacts: {F(hits, size)}")


def powers(d, shift=0):
    # Pairs encode exponents of X and log(n), where X^m=n log(n).
    def add(*xs):
        return tuple(map(sum, zip(*xs)))
    def mul(k, x):
        return tuple(k*t for t in x)
    m, p = 2*d*d+d-2, 3*d-2
    N, K, R = (m, -1), (p, 0), (p, -1)
    H, Q, B = (4*(d-1), 0), (2*(d-2)+shift, 0), (2*d*(d-1), 0)
    check(B == add(N, mul(-1, R)) == mul(F(d, 2), H), "length balance")
    check(B == add(H, mul(d-1, Q)), "stage length balance")
    check(K == add(H, mul(F(-1, 2), Q)), "partition cost balance")
    check(R == add(N, B, mul(-d, H)), "contact balance")
    check(R[0] < H[0] and Q[0] < min(H[0], K[0]), "scale separation")
    slope = F(3, 2)
    minimum = add(Q, mul(slope, add(R, mul(-1, H))))
    check(minimum == (F(d-2, 2), -slope) and minimum[0] > 0, "rounding")
    check(1-slope/2 == F(1, 4) and 1+slope*(d-1)-d == F(d-1, 2) > 0,
          "dyadic summability")
    a = F(p, m)
    check(a == {3: F(7, 19), 4: F(5, 17)}[d] and a < F(2, d+2), "power improvement")
    if d == 4:
        check(a/(1-a) == F(5, 12), "susceptibility transfer")
    return a


def test_mutations():
    # Each deliberately damaged construction must fail the named invariant.
    # Unexpected errors propagate. A surviving mutation fails the whole run.
    rejected = []

    def reject(label, expected, test):
        try:
            test()
        except AssertionError as exc:
            if str(exc) != expected:
                raise
            rejected.append(label)
        else:
            raise AssertionError("surviving mutation: "+label)

    reject("first instead of last extremum", "strict tail",
           lambda: audit_scalar((1, -1, 1), early=True))
    reject("drop the upward step", "strict unit",
           lambda: check(bridge((1, 2, 1), 4), "strict unit"))
    k, r = (1, 0, 0, 0), (0, 0, 0, 0)
    dense = [(2, 3, 4, 1, 1)]*2
    reject("omit transverse sign cancellation", "pair endpoint",
           lambda: check(vertices(unit_string(k, dense, cancel=False)+(4,), 4)[-1] ==
                         endpoint(k, r, 2, 1), "pair endpoint"))
    reject("ignore vertical offsets", "division inverse",
           lambda: check(extract(endpoint(k, r, 2, 1, False), 2, 1) == (k, r),
                         "division inverse"))
    reject("allow one extra residue", "endpoint uniqueness",
           lambda: check(endpoint(r, (4, 0, 0, 4), 2, 1) != endpoint(k, r, 2, 1),
                         "endpoint uniqueness"))
    reject("remove initial random displacement", "initial grid",
           lambda: seed_grid(4, 2, randomize=False))
    reject("reinsert erasures in forward order", "loop inverse",
           lambda: check_erasure((4, 1, -1, 2, -2, 4), 4, reverse=False))
    reject("increase the final block exponent", "stage length balance",
           lambda: powers(4, shift=1))
    check(len(rejected) >= 5, "negative control count")
    for label in rejected:
        print("REJECTED mutation -", label)
    print(f"Negative controls: {len(rejected)} rejected")


def main():
    print("PC-15460 | finite checks for the partial result")
    test_words()
    for d in (3, 4):
        family = test_saws(d)
        test_loops(d)
        test_stages(d, family)
        test_contacts(d)
        print(f"d={d} exact exponent: {powers(d)}")
    test_mutations()
    print("PASS | finite checks only, asymptotic proof requires mathematical review")


if __name__ == "__main__":
    main()
