"""Finite checks for PC-015458. No input files, randomness, or floating point."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial

E, N, W, S = range(4)
DX, DY = (1, 0, -1, 0), (0, 1, 0, -1)
EXPECTED = (1, 4, 12, 36, 100, 284, 780, 2172, 5916, 16268, 44100)


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def coords(word):
    x = y = 0
    out = [(x, y)]
    for a in word:
        x += DX[a]
        y += DY[a]
        out.append((x, y))
    return out


def levels(word):
    return [p[0] for p in coords(word)]


def simple(word):
    return len(set(coords(word))) == len(word) + 1


def bridge(word):
    if not word:
        return True
    h = levels(word)
    return min(h[1:]) > 0 and max(h) == h[-1] and simple(word)


def backward(word):
    return tuple(a ^ 2 for a in reversed(word))


def reflect(word, i):
    return word[:i] + tuple(a if a % 2 else a ^ 2 for a in word[i:])


def cuts(h):
    # Times, including both ends, by the single-crossing definition.
    cross = defaultdict(int)
    for x, y in zip(h, h[1:]):
        if x != y:
            cross[min(x, y)] += 1
    return [i for i in range(len(h) - 1)
            if h[i + 1] > h[i] and cross[h[i]] == 1] + [len(h) - 1]


def sign(word, i):
    y = DY[word[i - 1]] + DY[word[i]]
    return (y > 0) - (y < 0)


def saws(limit):
    seen = {(0, 0)}

    def walk(path, x, y):
        yield path
        if len(path) < limit:
            for a in range(4):
                z = (x + DX[a], y + DY[a])
                if z not in seen:
                    seen.add(z)
                    yield from walk(path + (a,), *z)
                    seen.remove(z)
    yield from walk((), 0, 0)


def last_max(h):
    return len(h) - 1 - h[::-1].index(max(h))


def window_ok(word, k, s):
    h = levels(word)
    p, e = max(h), h[-1]
    j = last_max(h)
    return (0 < j < len(word) and min(h[1:]) > 0 and e < k <= p <= k + s
            and k > s >= 0 and min(h[next(i for i, x in enumerate(h)
                                         if x >= k - s):]) >= e
            and sign(word, j) != 0 and simple(word))


def match(words, k, s):
    # Work on one class at a time. All rounds are simultaneous matches.
    words = sorted(words)
    require(len({(len(w), sign(w, last_max(levels(w)))) for w in words}) == 1,
            "mixed matching class")
    free, used, result = set(words), set(), {}
    data = {}
    witnesses = []
    for w in words:
        require(window_ok(w, k, s), "unprotected window")
        h = levels(w)
        j = last_max(h)
        data[w] = h, j, sign(w, j)
        for l in range(1, len(w)):
            if h[l] == max(h[l:]) and sign(w, l) == sign(w, j):
                z = reflect(w, l)
                if bridge(z):
                    witnesses.append((w, l, z))
    for i in range(1, len(words[0])):
        batch = {}
        for w in words:
            if w not in free:
                continue
            h, j, sg = data[w]
            if h[i] < k or h[i] != max(h[:i + 1]) or sign(w, i) != sg:
                continue
            z = reflect(w, i)
            if z in used or not simple(z):
                continue
            require(bridge(z) and levels(z)[-1] == 2 * h[i] - h[-1],
                    "matching height")
            require(i <= j and reflect(z, i) == w and z not in batch,
                    "round collision")
            batch[z] = (w, i)
        for z, (w, i0) in batch.items():
            free.remove(w)
            used.add(z)
            result[w] = (z, i0)
        for w, l, z in witnesses:
            if l > i and w in free:
                require(z not in used, "availability invariant")
        if not free:
            break
    require(not free and len(used) == len(words), "incomplete injection")
    return result


def check_counts(counts):
    require(tuple(counts) == EXPECTED, "rooted counts")


def stopping_check(pieces, m, omit_overshoots=False):
    # At z_m, the polynomial of hitting weights must evaluate to 1.
    # Certify by division over Z[z] in increasing powers, since P(0)-1=-1.
    arrive = [1] + [0] * (2*m-1)
    for i in range(m):
        for j in range(1, m+1):
            arrive[i+j] += arrive[i] * pieces[j]
    poly = [-1] + [0] * (m-1) + arrive[m:]
    if omit_overshoots:
        poly[m+1:] = [0] * (m-1)
    for i in range(m):
        coef = -poly[i]
        poly[i] += coef
        for j in range(1, m+1):
            poly[i+j] -= coef * pieces[j]
    require(not any(poly), "stopping polynomial")


def walk_checks():
    counts = [0] * len(EXPECTED)
    bridges = [1] + [0] * (len(EXPECTED) - 1)
    pieces = [0] * len(EXPECTED)
    pairs = [0, 0, 0]
    windows = defaultdict(set)
    turns = []
    nb = nstrict = 0
    for w in saws(len(counts) - 1):
        counts[len(w)] += 1
        if not w:
            continue
        h = levels(w)
        r = h.index(min(h))
        first, second = backward(w[:r]), (E,) + w[r:]
        require(not first or min(levels(first)[1:]) > 0, "strict first arm")
        require(min(levels(second)[1:]) > 0 and backward(first) + second[1:] == w,
                "split inverse")
        if min(h[1:]) <= 0:
            continue
        nstrict += 1
        pos, direction, prev = 0, 1, len(w) + 1
        while pos < len(w):
            end = pos + last_max([direction * z for z in h[pos:]])
            seg = w[pos:end]
            if direction == -1:
                seg = reflect(seg, 0)
            dh = direction * (h[end] - h[pos])
            require(bridge(seg) and 0 < dh < prev, "branch ordering")
            prev, pos, direction = dh, end, -direction
        j = last_max(h)
        if j < len(w) and h[-1] == min(h[j:]):
            turns.append(w)
            for k in range(h[-1] + 1, max(h) + 1):
                for s in range(max(h) - k, k):
                    if window_ok(w, k, s):
                        windows[(len(w), k, s, sign(w, j))].add(w)
        if j != len(w):
            continue
        nb += 1
        direct = [a for a in range(len(w) + 1) if bridge(w[:a]) and bridge(w[a:])]
        require(direct == cuts(h), "cut correspondence")
        bridges[len(w)] += 1
        pieces[len(w)] += int(len(direct) == 2)
        usable = [i for i in range(1, len(w)) if simple(reflect(w, i))]
        for i in usable:
            if h[i] < max(h[:i + 1]):
                continue
            for l in usable:
                if i >= l or h[l] != min(h[l:]):
                    continue
                t, u = h[i], h[l]
                if u > t and (sign(w, i) != sign(w, l) or h[-1] >= 2 * u or
                              any(x >= 2 * t - u and min(h[a:i + 1]) < 2 * t - h[-1]
                                  for a, x in enumerate(h[:i + 1]))):
                    continue
                z = reflect(reflect(w, i), l)
                require(z == reflect(reflect(w, l), i) and simple(z),
                        "two reflections")
                pairs[(u > t) - (u < t) + 1] += 1
    check_counts(counts)
    for n in range(1, len(counts)):
        require(bridges[n] == sum(pieces[j] * bridges[n-j] for j in range(1, n+1)),
                "renewal in length")
        if n >= 2:
            stopping_check(pieces, n)
    for r in range(16, 1025):
        m = r // 4
        require(r <= 8*m and 2*(2*m-1) <= r, "prescribed length recursion")
    print("piece counts for lengths 1..10:", *pieces[1:])
    print("stopping identities modulo piece polynomial verified for m=2..10")
    sources = earlier = collisions = 0
    for (_, k, s, _), group in sorted(windows.items()):
        result = match(group, k, s)
        sources += len(group)
        collisions += len(group) - len({reflect(w, last_max(levels(w))) for w in group})
        earlier += sum(i < last_max(levels(w)) for w, (_, i) in result.items())
    require(min(pairs) > 0 and earlier > 0 and collisions > 0, "exercise matching")
    print("walks through 10:", *counts)
    print("positive walks, nonempty bridges, two-reflection pairs (<,=,>):",
          nstrict, nb, *pairs)
    print("window classes, sources, early matches, last-peak collisions:",
          len(windows), sources, earlier, collisions)
    return turns


def power(n):
    return 1 << (n.bit_length() - 1)


def check_image(b, t, h):
    require(abs(h - t) <= b + 1 and h <= 2 * t + 1, "anchored height")


def turn_checks(turns):
    fixed, occupied = defaultdict(set), defaultdict(set)
    direct = reverse = anchored = secondary = 0
    # Longer examples exercise the secondary scale even for wide windows.
    extra = [(E,) * t + (N,) + (W,) * b for t in range(32, 76)
             for b in (16, 17, 31, 32, 35, 64) if b <= t]
    for w in turns + extra:
        p, e = max(levels(w)), levels(w)[-1]
        t, b = p, p - e
        d = power(b)
        if t <= 10:
            # Both a straight and a bent fixed block; both reading conventions.
            for v in [(E,) * 10, (E,) * 4 + (N,) + (E,) * 6]:
                for tail in [backward(w), (E,) * b + (N,) + (W,) * t]:
                    src = (E,) + v + tail
                    if not simple(src):
                        continue
                    a, s = 11, d // 2
                    k = a + d + ((b - d) // (s + 1)) * (s + 1)
                    j = last_max(levels(src))
                    key = (v, k, s, len(src), sign(src, j))
                    fixed[key].add(src)
                    reverse += tail == backward(w)
        src = (E,) + w
        h = levels(src)
        j, s = last_max(h), d // 16
        k = 1 + ((max(h) - 1) // (s + 1)) * (s + 1)
        z = reflect(src, j)
        require(bridge(z), "temporary unfolding")
        u = levels(z)
        q = next(u[i] for i in cuts(u) if k <= u[i] <= k + s)
        if q == max(h):
            i = next(i for i in cuts(u) if u[i] == q)
            require(reflect(z, i) == src and d <= u[-1] - q < 2 * d,
                    "direct renewal inverse")
            direct += 1
        else:
            l = power(max(h) - q)
            width = l // 2
            lo = q + l + ((max(h) - q - l) // (width + 1)) * (width + 1)
            key = (len(src), k, s, q, d, lo, min(width, k + s - lo), sign(src, j))
            occupied[key].add(src)
    for (v, k, s, _, _), group in sorted(fixed.items()):
        results = match(group, k, s)
        images = set()
        for src, (z, i) in results.items():
            start = 1 + len(v)
            out = (E,) + z[start:]
            b = max(levels(src)) - 11
            t = max(levels(src)) - levels(src)[-1]
            require(i > start and bridge(out) and out not in images, "fixed prefix")
            require(reflect((E,) + v + out[1:], i) == src, "prefix recovery")
            check_image(b, t, levels(out)[-1])
            images.add(out)
            anchored += 1
    for (_, k, s, q, d, lo, width, _), group in sorted(occupied.items()):
        for z, i in match(group, lo, width).values():
            h = levels(z)
            c = cuts(h)
            require(next(h[a] for a in c if k <= h[a] <= k + s) == q,
                    "first renewal preserved")
            pieces = [z[a:b] for a, b in zip(c, c[1:])]
            rev = tuple(a for piece in reversed(pieces) for a in piece)
            r = levels(rev)
            require(bridge(rev) and h[-1] - q in {r[a] for a in cuts(r)}
                    and d <= 2 * (h[-1] - q) <= 8 * d, "reversed renewal")
            secondary += 1
    require(min(direct, reverse, anchored, secondary) > 0, "turn coverage")
    print("fixed-prefix sources, reverse trials, direct and secondary renewals:",
          anchored, reverse, direct, secondary)


def check_coefficient(n, a, b, same, count, length):
    bound = F(8 * a, n) if same else F(64 * a * b, n * n)
    require(F(count, length * length) <= bound, "block sampling coefficient")


def sample_checks():
    count = 0
    # The two real levels are integrated on their exact unit cells.
    n = 16
    for size in range(1, 6):
        for hs in product((1, 2, 3, 5, 9, 12, 19, 30), repeat=size):
            h = sum(hs)
            if not n <= h < 2 * n:
                continue
            count += 1
            cells = [i for i, a in enumerate(hs) for _ in range(a)]
            width = n // 8
            marks = defaultdict(int)
            for a, b in product(range(width, 2 * width), repeat=2):
                i, j = cells[a], cells[h - 1 - b]
                marks[i, j] += 1
            require(sum(marks.values()) == width * width, "sampling normalization")
            for (i, j), mass in marks.items():
                require(i <= j and 2 * sum(hs[i:j+1]) >= n and
                        4 * max(sum(hs[:i]), sum(hs[j+1:])) <= n, "central block")
                check_coefficient(n, hs[i], hs[j], i == j, mass, width)
    print("middle-block strings integrated exactly:", count)


def renewal_checks():
    laws = ({1: 1}, {2: 1, 17: 2, 257: 5},
            {1: 1, 2: 1, 4: 1, 8: 1, 16: 1, 32: 1, 64: 1, 128: 1},
            {1: 2, 7: 3, 36: 2, 91: 1}, {1: 1, 10000: 3})
    trials = 0
    for raw in laws:
        law = {a: F(p, sum(raw.values())) for a, p in raw.items()}

        def A(r):
            return F(r, 1) / sum(p * min(a, r) for a, p in law.items())

        def f(r):
            return sum(p * a for a, p in law.items() if a <= r)

        u = [F(1)]
        U = [F(1)]
        for j in range(1, 321):
            u.append(sum((p * u[j-a] for a, p in law.items() if a <= j), F(0)))
            U.append(U[-1] + u[-1])
            require(A(j) <= 4 * U[j] <= 24 * A(j) and A(j) <= A(2*j) <= 2*A(j),
                    "renewal comparison")
        for d in (4, 8, 16, 32, 64):
            hit = sum(u[i] * p for i in range(d//2)
                      for a, p in law.items() if d//2 <= i+a <= 4*d)
            require(hit * U[d] <= U[5*d] - U[d//4] <= 4*U[5*d]**2*f(5*d)/d,
                    "renewal marking")
            require(f(5*d) / F(16*d) <= 1/A(8*d) - 1/A(16*d), "truncated moment")
            require(f(2*d) / F(4*d) <= 1/A(2*d) - 1/A(4*d), "block moment")
            for i in range(321-d):
                require(U[i+d] - (U[i-1] if i else 0) <= U[d], "interval mass")
                trials += 1
        # Exponentiated versions of (11), without numerically taking logarithms.
        sizes = [2**j for j in range(16)]
        for K in (2, 9, 2**40):
            lhs = F(1)
            for D in sizes:
                if D >= 16:
                    mult = 1 + sum(A(D) < K*A(d) for d in sizes if d <= D)
                    lhs *= (A(4*D)/A(D))**mult
            rhs = (A(4*sizes[-1])/A(16))**2 * (4*K)**(2*len(sizes))
            require(lhs <= rhs, "scale telescope")
    print("renewal laws, interval tests, product telescopes:", len(laws), trials, 3*len(laws))


# An edge 0 or 1 is small and directs its long end to the left or right.
# An edge 2 or 3 is large with the same convention.
def components(edges, wrong=False):
    incoming = {j + e for j, e in enumerate(edges) if e < 2}
    groups, diffuse = [], []
    left = 0
    for end in [j for j, e in enumerate(edges) if e < 2] + [len(edges)]:
        targets = [v for v in range(left, end+1) if v in incoming]
        chosen = left if wrong or not targets else targets[0]
        groups.append(chosen)
        diffuse.append(chosen in incoming)
        left = end + 1
    require(len(groups) == 1 + sum(e < 2 for e in edges), "component count")
    require(all(x or y for x, y in zip(diffuse, diffuse[1:])), "adjacent atoms")
    return groups


def disjoint(edges, chosen, mode):
    used = set()
    for v in chosen:
        support = {("block", v)}
        for j in (v-1, v):
            if not 0 <= j < len(edges):
                continue
            e = edges[j]
            long_end = j + e % 2
            short_end = 2*j + 1 - long_end
            if mode == "components" and e < 2 and v != long_end:
                continue
            support.add(("edge", j))
            if (mode == "third" or (mode == "components" and e >= 2)
                    or (mode == "even" and e < 2 and v == short_end)
                    or mode == "shared"):
                support.add(("block", short_end))
        require(used.isdisjoint(support), "shared random factor")
        used.update(support)


def power_test(k, s, m, L, exponent=2):
    # Cube the inequality so max(k/3,s) need not be integral.
    g = k-1-s
    require((L**s * m**g)**3 <= (L * m**exponent)**max(k, 3*s),
            "mixed exponent")


def path_checks():
    cases = powers = 0
    for k in range(1, 9):
        for edges in product(range(4), repeat=k-1):
            disjoint(edges, components(edges), "components")
            disjoint(edges, range(1, k-1, 2), "even")
            disjoint(edges, range(1, k-1, 3), "third")
            cases += 1
    for k in range(1, 101):
        for s in range(k):
            for m in (1, 2, 7, 31, 64):
                power_test(k, s, m, 64)
                powers += 1
    print("oriented junction assignments, cubed inequalities:", cases, powers)


def order_checks():
    tested = possible = 0
    # B=1. Choose one diffuse law with gaps just above 48 and one atomic law.
    # Counts are exact under the uniform product law on these supports.
    laws = ((0, 1), (-100, -49, 2, 53, 104))
    for n in range(1, 7):
        for flags in product(range(2), repeat=n):
            if any(not a and not b for a, b in zip(flags, flags[1:])):
                continue
            hist = defaultdict(int)
            total = 1
            for f in flags:
                total *= len(laws[f])
            for row in product(*(laws[f] for f in flags)):
                tested += 1
                # Feasible strict real corrections within +/-6.
                if any(row[i] + 6 <= row[j] - 6
                       for i in range(n) for j in range(i+1, n)):
                    continue
                possible += 1
                mask = tuple(i for i in range(n-1) if abs(row[i]-row[i+1]) <= 24)
                hit = {v for i in mask for v in (i, i+1)}
                rem = [row[i] for i in range(n) if i not in hit]
                require(all(a > b for a, b in zip(rem, rem[1:])), "remaining order")
                hist[mask] += 1
            for mask, count in hist.items():
                hit = {v for i in mask for v in (i, i+1)}
                paired = set()
                for i in mask:
                    if i not in paired:
                        paired.update((i, i+1))
                require(3 * len(paired) >= 2*len(hit), "disjoint close pairs")
                # Each selected pair costs at most 1/5; remaining types order.
                div = 5**(len(paired)//2)
                for f in range(2):
                    div *= factorial(sum(i not in hit and flags[i] == f for i in range(n)))
                require(count * div <= total, "order probability bound")
    print("finite ordered arrays tested, feasible:", tested, possible)


def negatives():
    # Each mutation must fail its intended check, not just any exception.
    def reject(name, message, check, *args):
        try:
            check(*args)
        except AssertionError as exc:
            require(str(exc) == message, "unexpected negative-control failure")
            print("REJECTED", name, "-", message)
        else:
            raise AssertionError("mutation survived: " + name)

    bad = list(EXPECTED)
    bad[4] += 8  # Allow the rooted four-step square returns.
    reject("allow square returns", "rooted counts", check_counts, bad)
    reject("forget the anchor height shift", "anchored height", check_image, 1, 4, 16)
    reject("underweight a spanning piece", "block sampling coefficient",
           check_coefficient, 32, 1, 1, True, 16, 4)
    reject("select first vertex without checking arrows", "adjacent atoms",
           components, (2, 0), True)
    reject("reuse the odd anchor on both sides", "shared random factor",
           disjoint, (2, 0, 1, 2), (1, 3), "shared")
    reject("omit a factor of m", "mixed exponent", power_test, 9, 3, 8, 8, 1)
    reject("retain adjacent branch tests", "shared random factor",
           disjoint, (2,), (0, 1), "even")
    # A strict walk that violates the protection after visiting the high row.
    word = (E, E, E, N, W, W, N, E, E, E, N, W, W)
    reject("drop window protection", "unprotected window", match, [word], 3, 1)
    reject("discard renewal overshoots", "stopping polynomial",
           stopping_check, (0, 1, 2), 2, True)


if __name__ == "__main__":
    print("PC-015458 | exact finite checks | Partial Result")
    turn_checks(walk_checks())
    sample_checks()
    renewal_checks()
    path_checks()
    order_checks()
    negatives()
    print("PASS | 9 mutations rejected | no asymptotic inference from finite data")

