"""Finite, deterministic audits for PC-14896. No files or network are used.

Run with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Only integer and rational arithmetic is used. The asymptotic proof is in proof.md.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def check(ok, name):
    if not ok:
        raise AssertionError(name)


def fall(n, r):
    return comb(n, r) * factorial(r)


def partitions(n):
    """Each unordered partition exactly once, in order of first label."""
    if n == 0:
        yield ()
        return
    for blocks in partitions(n - 1):
        yield blocks + ((n - 1,),)
        for i, block in enumerate(blocks):
            yield blocks[:i] + (block + (n - 1,),) + blocks[i + 1:]


def profiles(mutation=""):
    u = F(3, 5)  # absence probability
    cases = 0
    for n in range(1, 10):
        hist = Counter(tuple(sorted(map(len, b))) for b in partitions(n))
        check(sum(hist.values()) == [1, 1, 2, 5, 15, 52, 203, 877, 4140, 21147][n],
              "partition enumeration")
        for s, count in hist.items():
            r = sum(comb(j, 2) for j in s)
            mult = prod(factorial(m) for m in Counter(s).values())
            label = 1 if mutation == "ordered" else mult
            a = factorial(n) * u**r / (label * prod(factorial(j) for j in s))
            check(a == count * u**r, "profile normalization")
            diagonal = F(n**n, factorial(n)) * mult
            for j in s:
                diagonal *= F(factorial(j), n**j) / u**comb(j, 2)
            check(diagonal * a == 1, "diagonal identity")
            cases += 1
        # Compare the exponential generating function to the partition counts.
        row = [F(1)] + [F(0)] * n
        for k in range(1, n + 1):
            row = [sum((row[i-j] * u**comb(j, 2) / factorial(j)
                        for j in range(1, min(4, i) + 1)), F(0)) for i in range(n+1)]
            got = sum(count * u**sum(comb(j, 2) for j in s)
                      for s, count in hist.items() if len(s) == k and max(s) <= 4)
            check(row[n] * factorial(n) / factorial(k) == got, "coefficient identity")
    return cases


def overlap(mutation=""):
    """Enumerate the two label sequences on common vertices independently."""
    tested = 0
    base = F(9, 7)
    for sizes in [(3, 3), (4, 2), (3, 2, 1), (2, 2, 2)]:
        x = sum(sizes)
        k = len(sizes)
        labels = tuple(i for i, s in enumerate(sizes) for _ in range(s))
        for d in range(x + 1):
            same = x - d
            seq = Counter(permutations(labels, same))
            tables = Counter()
            for lft, nl in seq.items():
                for rgt, nr in seq.items():
                    table = [0] * (k*k)
                    for i, j in zip(lft, rgt):
                        table[i*k+j] += 1
                    tables[tuple(table)] += nl * nr
            total = fall(x, same)**2
            check(sum(tables.values()) == total, "common slots")
            exact = sum(freq * base**sum(comb(z, 2) for z in table)
                        for table, freq in tables.items()) / total
            expanded = F(0)
            majorant = F(0)
            ranges = [[0] + list(range(2, min(a, b)+1)) for a in sizes for b in sizes]
            for marks in product(*ranges):
                s = sum(marks)
                if s > x:
                    continue
                rows = [sum(marks[i*k:(i+1)*k]) for i in range(k)]
                cols = [sum(marks[j::k]) for j in range(k)]
                capacity = prod(fall(a, r)*fall(a, c) for a, r, c in zip(sizes, rows, cols))
                if not capacity:
                    continue
                marked = [(i, z) for i, z in enumerate(marks) if z]
                observed = sum(freq * prod(comb(tab[i], z) for i, z in marked)
                               for tab, freq in tables.items())
                denom = prod(factorial(z) for _, z in marked)
                common = x if mutation == "ignore deficit" else same
                formula = F(fall(common, s)*capacity, fall(x, s)**2 * denom)
                check(formula == F(observed, total), "factorial overlap")
                weight = prod(base**comb(z, 2)-1 for _, z in marked)
                exact_mark = sum(freq for tab, freq in tables.items()
                                 if all(tab[i] == z for i, z in marked))
                expanded += weight * F(exact_mark, total)
                majorant += weight * formula
                tested += 1
            check(expanded == exact <= majorant, "expansion majorization")
    return tested


def graph_experiment(mutation=""):
    """Condition on two specified independent triples on seven vertices.

    The other pairs have fixed edge probability 2/5. Retain partitions
    with one specified triple and a residual pair plus two singletons.
    """
    blocks = ((0, 1, 2), (3, 4, 5))
    forced = set(e for b in blocks for e in combinations(b, 2))
    edges = [e for e in combinations(range(7), 2) if e not in forced]
    m = len(edges)
    bit = {e: 1 << i for i, e in enumerate(edges)}
    extra = [sum(bit.get(e, 0) for e in combinations(triple, 2))
             for triple in combinations(range(7), 3) if triple not in blocks]
    # One residual pair joining the unused triple to vertex 6.
    required = [bit[i, 6] for i in range(6)]
    check(len(required) == 2 * 3 and m == 15 and min(extra) > 0, "forced system")
    p = F(2, 5)
    absent = 1-p
    t = F(7, 6)
    # Compare tilted first and second moments by two independent sums.
    # First sum over graphs, retaining a histogram for avoidance probabilities.
    good = []
    sums = [Counter() for _ in range(3)]
    for g in range(1 << m):
        if all(g & r for r in extra):
            e = g.bit_count()
            y = sum((g & b) == 0 for b in required)
            good.append((g, e))
            for power in range(3):
                sums[power][e] += y**power
    check(0 < len(good) < 1 << m, "nontrivial conditioning")
    result = []
    for power in (0, 1, 2):
        value = sum(v * (p*t**power)**e * absent**(m-e) for e, v in sums[power].items())
        # Second sum over tuples of partitions, then impose their joint absences.
        phi = absent + p*t**power
        pp = p*t**power / phi
        cache = {}
        by_pairs = F(0)
        for pair in product(required, repeat=power):
            union = 0
            for mask in pair:
                union |= mask
            free = m - union.bit_count()
            if union not in cache:
                dist = Counter(e for g, e in good if not (g & union))
                cache[union] = sum(v * pp**e * (1-pp)**(free-e) for e, v in dist.items())
            cost = union.bit_count()
            if mutation == "double charge":
                cost = power
            if mutation == "omit avoidance":
                by_pairs += absent**cost * phi**(m-cost)
            else:
                by_pairs += absent**cost * phi**(m-cost) * cache[union]
        check(value == by_pairs, "tilted conditioning")
        result.append(value)
    check(0 < result[1]**2 <= result[0]*result[2], "conditional moments")
    # Product lower bound and the exponential upper bound (22), using
    # a rigorous series enclosure of exp(sum probabilities - Delta).
    probabilities = [absent**a.bit_count() for a in extra]
    delta = sum(absent**(a | b).bit_count() for i, a in enumerate(extra)
                for b in extra[:i] if a & b)
    check(prod(1-x for x in probabilities) <= result[0], "product lower bound")
    # A second product example with a nonvacuous upper bound.
    p0 = F(1, 10)
    events = [0b00011, 0b00110, 0b11000, 0b10100]
    exact = sum(p0**g.bit_count()*(1-p0)**(5-g.bit_count()) for g in range(32)
                if all((g & b) != b for b in events))
    diff = sum(p0**b.bit_count() for b in events) - sum(
        p0**(a | b).bit_count() for i, a in enumerate(events) for b in events[:i] if a & b)
    check(0 < diff < 1 and delta > 0, "dependency correction")
    # exp(diff) <= partial sum through 8 + term_9/(1-diff/10).
    eup = sum(diff**i / factorial(i) for i in range(9))
    eup += diff**9 / factorial(9) / (1-diff/10)
    check(exact * eup <= 1, "avoidance upper bound")
    return len(good)


def planting(mutation=""):
    """Exact likelihood, total variation, overlap variance and disjoint lists."""
    n, a = 6, 3
    all_edges = list(combinations(range(n), 2))
    pieces = list(combinations(range(n), a))
    masks = [sum(1 << all_edges.index(e) for e in combinations(b, 2)) for b in pieces]
    m = len(all_edges)
    totals = Counter()
    disjoint = Counter()
    direct_plant = Counter()
    # Independent way to sample the planted law: loop over free bit assignments.
    full = (1 << m)-1
    for mask in masks:
        free = full ^ mask
        g = free
        while True:
            direct_plant[g] += 1
            if not g:
                break
            g = (g-1) & free
    mu = F(comb(n, a), 2**comb(a, 2))
    normalizer = len(masks) * (1 << (m-comb(a, 2)))
    tv = F(0)
    for g in range(1 << m):
        sets = [i for i, mask in enumerate(masks) if not (g & mask)]
        count = len(sets)
        totals[count] += 1
        if count <= 2 and len(set(v for i in sets for v in pieces[i])) == count*a:
            disjoint[count] += 1
        ratio = F(direct_plant[g] * (1 << m), normalizer)
        predicted = F(count, 1) / mu if mutation != "flat plant" else F(1)
        check(ratio == predicted, "plant likelihood")
        tv += abs(ratio-1)
    tv /= 2*(1 << m)
    variance = sum(freq*(x-mu)**2 for x, freq in totals.items()) / (1 << m)
    prob = F(1, 2**comb(a, 2))
    covariance = mu*(1-prob)
    for z in range(2, a):
        cnt = comb(n, a)*comb(a, z)*comb(n-a, a-z)
        covariance += cnt * prob**2 * (2**comb(z, 2)-1)
    check(variance == covariance and 4*mu**2*tv**2 <= variance, "plant variance")
    for h in range(3):
        wanted = {tuple(range(a*i, a*(i+1))) for i in range(h)}
        one_list = sum(all((not (g & mask)) == (b in wanted)
                           for b, mask in zip(pieces, masks)) for g in range(1 << m))
        copies = fall(n, a*h) // (factorial(a)**h * factorial(h))
        check(disjoint[h] == copies * one_list, "disjoint list multiplicity")
    return mu, variance, tv


def algebra(mutation=""):
    """Exact rational checks of cancellation, the subset sum, and the slope."""
    cases = 0
    for h in range(12):
        for y in [F(1, 19), F(3, 2), F(11, 2)]:
            terms = [(1 if mutation == "omit subset" else comb(h, i))*y**i
                     for i in range(h+1)]
            check(sum(terms) == (1+y)**h <= (h+1)*max(terms), "subset entropy")
            cases += 1
    for p in (F(1, 7), F(3, 5), F(1, 2)):
        for r, m in [(7, 50), (11, 103), (53, 4096)]:
            # Quadratic coefficient in (31) after scaling R to z*R, v to z*v.
            v = F(r, m) if mutation == "wrong tilt" else r/((1-p)*m)
            prefactor = m*p*(1-p)*v*v - 2*r*p*v
            check(prefactor + p*r*r/((1-p)*m) == 0, "quadratic cancellation")
            cases += 1
    for t in (F(23, 2), F(600), F(117, 5)):
        for u_minus_L in (F(12), F(50, 3)):
            d = t*(u_minus_L+1)-1
            slope = u_minus_L/d
            g = t+(t-1)/u_minus_L
            check(slope*g == 1 and t*(1-t*slope) == t*(t-1)/d, "slope identity")
            cases += 1
    return cases



# Outward integer intervals at a fixed binary denominator. No floating point.
SCALE = 1 << 152


def ceil_div(a, b):
    return -((-a)//b)


def log_bounds(num, den=1):
    """Enclose log(num/den) using 2 atanh, with rigorous geometric remainder."""
    check(num >= den > 0, "log domain")
    shift = (num.bit_length() - den.bit_length())
    if den << shift > num:
        shift -= 1

    def reduced(a, b):
        check(b <= a <= 2*b, "range reduction")
        # y=(a-b)/(a+b) in [0,1/3]. Use interval recurrence for y^(2i+1).
        lo = ((a-b)*SCALE)//(a+b)
        hi = ceil_div((a-b)*SCALE, a+b)
        xx_lo, xx_hi = lo*lo//SCALE, ceil_div(hi*hi, SCALE)
        low = high = 0
        for j in range(1, 100, 2):
            low += 2*lo//j
            high += ceil_div(2*hi, j)
            lo = lo*xx_lo//SCALE
            hi = ceil_div(hi*xx_hi, SCALE)
        return low, high + ceil_div(2*hi*9, 101*8)

    low, high = reduced(num, den << shift)
    a, b = reduced(2, 1)
    return low+shift*a, high+shift*b


def phase(mutation=""):
    """Bracket actual crossings of mu_j / (n^(1/5) L^(-5/2)) for p=5/(2L)."""
    def bracket(n, j):
        # 10 log of the ratio equals 10 log binom - 10 q binom(j,2) - 2L + 25 log L.
        low, high = log_bounds(n)
        log_l = log_bounds(low, SCALE)[0], log_bounds(high, SCALE)[1]
        qlow = log_bounds(2*high, 2*high-5*SCALE)[0]
        qhigh = log_bounds(2*low, 2*low-5*SCALE)[1]
        # j log(n)-log(j!) + log prod(1-i/n), last log in [-j^2/n,0]
        fl, fh = log_bounds(factorial(j))
        cl = j*low - fh - ceil_div(j*j*SCALE, n)
        ch = j*high - fl
        check(2*j < n, "finite size bound")
        a = 10*cl - 10*qhigh*comb(j, 2) - 2*high + 25*log_l[0]
        b = 10*ch - 10*qlow*comb(j, 2) - 2*low + 25*log_l[1]
        check(a <= b, "interval order")
        return a, b

    crossings = []
    for j, low, high in [(3000, 80, 110), (6000, 110, 150), (9000, 150, 190)]:
        left, right = 1 << low, 1 << high
        check(bracket(left, j)[1] < 0 < bracket(right, j)[0], "phase endpoints")
        while (right-left)*(1 << 30) > left:
            middle = (left+right)//2
            a, b = bracket(middle, j)
            if b < 0:
                left = middle
            elif a > 0:
                right = middle
            else:
                raise AssertionError("increase interval precision")
        a, b = bracket(left, j)[0], bracket(right, j)[1]
        check(-SCALE < a*1000 < 0 < b*1000 < SCALE, "phase precision")
        # The upper endpoint lies in the required supply band with gamma=9/20.
        ll, lh = log_bounds(right)
        ll2, lh2 = log_bounds(ll, SCALE)[0], log_bounds(lh, SCALE)[1]
        logmu10_hi = b+2*lh-25*ll2
        logmu10_lo = 2*ll-25*lh2
        check(0 < logmu10_lo <= logmu10_hi and 2*logmu10_hi < 9*ll, "supply upper threshold")
        # Exact ratio for j-1 versus j.
        qlo = log_bounds(2*lh, 2*lh-5*SCALE)[0]
        tilt = 0 if mutation == "drop ratio tilt" else (j-1)*qlo
        logprev10_lo = logmu10_lo + 10*(tilt+log_bounds(j)[0]-lh)
        check(2*logprev10_lo > 9*lh, "preceding supply")
        crossings.append((j, left, right))
    return crossings


def connected(mutation=""):
    """Direct connected graph weights vs the unordered group expansion."""
    tau = F(2, 7)
    connected_weight = {}
    for n in range(2, 7):
        edges = list(combinations(range(n), 2))
        counts = Counter()
        for g in range(1 << len(edges)):
            labels = list(range(n))
            for i, (a, b) in enumerate(edges):
                if g & (1 << i):
                    x, y = labels[a], labels[b]
                    if x != y:
                        labels = [x if c == y else c for c in labels]
            if len(set(labels)) == 1:
                counts[g.bit_count()] += 1
        connected_weight[n] = sum(freq*tau**e for e, freq in counts.items())
        check(connected_weight[n] <= n**(n-1)*tau**(n-1)*(1+tau)**comb(n, 2),
              "tree estimate")
        # Ordered lists of disjoint groups in one cell, arbitrary singletons.
        reconstructed = F(1)
        for length in range(1, n//2+1):
            for sizes in product(range(2, n+1), repeat=length):
                if sum(sizes) > n:
                    continue
                term = fall(n, sum(sizes)) * prod(connected_weight[s]/factorial(s) for s in sizes)
                reconstructed += term / (1 if mutation == "repeat groups" else factorial(length))
        check(reconstructed == (1+tau)**comb(n, 2), "component reconstruction")
    return connected_weight[6]


def deficits(mutation=""):
    """Independent enumeration of the matched-row deficit summation."""
    cases = 0
    for k in range(1, 5):
        counts = {0: F(1)}
        for _ in range(k):
            nxt = Counter()
            for j, value in counts.items():
                for a in range(10-j):
                    for b in range(10-j-a):
                        denom = factorial(a) * (1 if mutation == "free column" else factorial(b))
                        nxt[j+a+b] += value/denom
            counts = nxt
        for j in range(10):
            check(counts[j] == F((2*k)**j, factorial(j)), "deficit factorials")
            cases += 1
    for h in range(9):
        for l in range(h+1):
            start = set(range(l))
            dist = Counter(len(start-set(sub)) for sub in combinations(range(h), l))
            for j in range(l+1):
                check(dist[j] == comb(l, j)*comb(h-l, j), "common support distance")
                cases += 1
    return cases


def transition(mutation=""):
    """Rigorous log brackets for smooth K=17 and the half-unit coefficients."""
    def bounds(n, j):
        ll, lh = log_bounds(n)
        ml, mh = log_bounds(ll, SCALE)[0], log_bounds(lh, SCALE)[1]
        # p=2/L + K log L / L^2. Enclose p before evaluating -log(1-p).
        k = 17
        lower = (2*SCALE*SCALE)//lh + (k*ml*SCALE*SCALE)//(lh*lh)
        upper = ceil_div(2*SCALE*SCALE, ll) + ceil_div(k*mh*SCALE*SCALE, ll*ll)
        check(0 < lower < upper < SCALE, "transition p")
        ql = log_bounds(SCALE, SCALE-lower)[0]
        qh = log_bounds(SCALE, SCALE-upper)[1]
        fl, fh = log_bounds(factorial(j))
        check(2*j < n, "transition domain")
        # log(mu_j/L^6)
        low = j*ll-fh-ceil_div(j*j*SCALE, n)-comb(j, 2)*qh-6*mh
        high = j*lh-fl-comb(j, 2)*ql-6*ml
        check(low <= high, "transition interval order")
        return low, high

    left, right, j = 1 << 110, 1 << 170, 5000
    check(bounds(left, j)[1] < 0 < bounds(right, j)[0], "transition endpoints")
    while (right-left)*(1 << 30) > left:
        mid = (left+right)//2
        a, b = bounds(mid, j)
        if a > 0:
            right = mid
        elif b < 0:
            left = mid
        else:
            raise AssertionError("insufficient transition precision")
    check(-SCALE < bounds(left, j)[0]*1000 < 0 < bounds(right, j)[1]*1000 < SCALE,
          "transition bracket")
    for k in range(10, 24):
        # b has L exponent K/2 - 5/2, and D has exponent 3.
        exponent = (F(k, 2)-F(5, 2))/2 - 3
        check(exponent == F(k-17, 4), "transition power")
    for p in (F(1, 9), F(1, 2), F(2, 3)):
        r, m = 14, 101
        v = r/((1-p)*m)
        d = p*r*r/((1-p)*m)
        first = -p*r*v + m*p*(1-p)*v*v/2
        diagonal = -m*p*(1-p)*v*v/2 + (2 if mutation == "diagonal tilt" else 1)*p*r*v
        check(first == -d/2 and diagonal == d/2, "half-unit corrections")
    return j, left, right


def main():
    print("PC-14896 | deterministic finite checks")
    print("PASS connected components, six-vertex weight:", connected())
    print("PASS deficit and subset distance identities:", deficits())
    print("PASS K=17 crossing j=%d: [%d,%d] / half-unit corrections" % transition())
    print("PASS profiles / coefficients / diagonal:", profiles())
    print("PASS overlap marks / exact expansion:", overlap())
    print("PASS graph conditioning / tilted moments, accepted graphs:", graph_experiment())
    mean, variance, tv = planting()
    print("PASS planting / disjoint lists: mean=%s variance=%s TV=%s" % (mean, variance, tv))
    print("PASS subset / tilt / slope identities:", algebra())
    for j, low, high in phase():
        print("PASS c=5/2 crossing j=%d: [%d,%d]" % (j, low, high))
    controls = [
        (connected, "repeat groups", "component reconstruction"),
        (deficits, "free column", "deficit factorials"),
        (transition, "diagonal tilt", "half-unit corrections"),
        (profiles, "ordered", "profile normalization"),
        (overlap, "ignore deficit", "factorial overlap"),
        (graph_experiment, "double charge", "tilted conditioning"),
        (graph_experiment, "omit avoidance", "tilted conditioning"),
        (planting, "flat plant", "plant likelihood"),
        (algebra, "omit subset", "subset entropy"),
        (algebra, "wrong tilt", "quadratic cancellation"),
        (phase, "drop ratio tilt", "preceding supply"),
    ]
    for function, name, reason in controls:
        try:
            function(name)
        except AssertionError as error:
            if str(error) != reason:
                raise
            print("REJECTED %s [%s]" % (name, reason))
        else:
            raise AssertionError("mutation survived: " + name)
    print("PASS all checks, %d deliberate mutations rejected" % len(controls))
    print("Finite audits only. Asymptotic estimates require proof review.")


if __name__ == "__main__":
    main()
