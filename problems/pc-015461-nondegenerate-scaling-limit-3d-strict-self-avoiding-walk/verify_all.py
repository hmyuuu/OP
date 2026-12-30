"""Finite checks for PC-15461. Only integer and rational arithmetic.
No imports of project code, no files, no network, no random choices.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

STEPS = dict(X=(1, 0, 0), x=(-1, 0, 0), Y=(0, 1, 0),
             y=(0, -1, 0), Z=(0, 0, 1), z=(0, 0, -1))
RX = str.maketrans("Xx", "xX")
RY = str.maketrans("Yy", "yY")
TRANS = str.maketrans("XxZz", "xXzZ")
ORIGIN = (0, 0, 0)


def require(ok, why):
    if not ok:
        raise AssertionError(why)


def plus(p, d):
    return p[0]+d[0], p[1]+d[1], p[2]+d[2]


def points(word):
    p = ORIGIN
    yield p
    for s in word:
        p = plus(p, STEPS[s])
        yield p


def simple(word):
    return len(set(points(word))) == len(word)+1


def profile(word, axis=1):
    values = [0]
    for s in word:
        values.append(values[-1] + STEPS[s][axis])
    return values


def is_bridge(y, strict_top=False):
    if len(y) == 1:
        return True
    return min(y[1:]) > 0 and (max(y[:-1]) < y[-1] if strict_top
                                else max(y) == y[-1])


def cuts(y):
    # Unique crossings, counted independently from the extremum definition.
    freq = Counter(min(p, q) for p, q in zip(y, y[1:]) if p != q)
    return tuple(i for i in range(len(y)-1)
                 if y[i+1] > y[i] and freq[y[i]] == 1) + (len(y)-1,)


def extremum_cuts(y):
    return tuple(i for i in range(len(y)-1)
                 if max(y[:i+1]) == y[i] < min(y[i+1:])) + (len(y)-1,)


def opposite(atom):
    return "Y" + atom[:0:-1].translate(TRANS)


def left_right(word):
    x = profile(word, 0)
    return max(x), max(x)-x[-1]


def walk_tree(limit):
    visited = {ORIGIN}

    def extend(word, p):
        yield word
        if len(word) == limit:
            return
        for s, d in STEPS.items():
            q = plus(p, d)
            if q not in visited:
                visited.add(q)
                yield from extend(word+s, q)
                visited.remove(q)

    yield from extend("", ORIGIN)


def span_unfold(word):
    y = profile(word)
    m = y.index(min(y))
    parts = (word[:m][::-1].swapcase(), word[m:])
    image = ""
    lists = []
    for tail in parts:
        tail = "Y" + tail
        spans = []
        sign = 1
        while tail:
            h = profile(tail)
            peak = max(h) if sign == 1 else min(h)
            end = len(h)-1-h[::-1].index(peak)
            require(end > 0 and (not spans or abs(peak) < spans[-1]),
                    "positive decreasing spans")
            spans.append(abs(peak))
            image += tail[:end] if sign == 1 else tail[:end].translate(RY)
            tail = tail[end:]
            sign *= -1
        lists.append(spans)
    z = profile(image)
    require(is_bridge(z) and simple(image) and z[-1] >= max(y)-min(y),
            "single unfolded bridge")
    pos = 0
    level = 0
    restored = []
    for spans in lists:
        tail = ""
        for r, span in enumerate(spans):
            level += span
            end = len(z)-1-z[::-1].index(level)
            piece = image[pos:end]
            tail += piece if r % 2 == 0 else piece.translate(RY)
            pos = end
        require(tail.startswith("Y"), "added step")
        restored.append(tail[1:])
    require(restored[0][::-1].swapcase()+restored[1] == word,
            "span lists invert")


def records(y):
    found = set()
    for r in range(1, y[-1]):
        last = max(t for t in range(1, len(y))
                   if y[t-1] == r and y[t] == r+1)
        i = max(range(last), key=lambda t: (y[t], t))
        j = min(range(i, len(y)), key=lambda t: (y[t], -t))
        require(0 < i < j < last and y[j] <= r < y[i], "slab coverage")
        require(max(y[i+1:j+1]) < y[i] and min(y[j+1:]) > y[j],
                "strict descent bounds")
        found.add((i, j))
    intervals = sorted(found)
    require(all(a[1] < b[0] for a, b in zip(intervals, intervals[1:])),
            "disjoint descent times")
    require(sum(y[i]-y[j] for i, j in intervals) >= y[-1]-1,
            "total descent")
    return intervals


def flip(word, spans):
    for i, j in spans:
        word = word[:i]+word[i:j].translate(RY)+word[j:]
    return word


def check_image(word, selected, out, gain=2, bound=3, spatial=True):
    y = profile(word)
    z = profile(out)
    delta = sum(y[i]-y[j] for i, j in selected)
    require(is_bridge(z) and (not spatial or simple(out)), "unfold simplicity")
    require(z[-1] == y[-1]+gain*delta, "height gain")
    boundary = cuts(z)
    require(len(boundary)-2 <= bound*delta, "new singleton bound")
    require(all(i in boundary and j in boundary for i, j in selected),
            "selected endpoints")
    require(flip(out, selected) == word, "descent inverse")


def inspect_atom(word, spatial):
    intervals = records(profile(word))
    count = 0
    for size in range(len(intervals)+1):
        for selected in combinations(intervals, size):
            check_image(word, selected, flip(word, selected), spatial=spatial)
            count += 1
    return count, len(intervals)


def cubic():
    walks = [0]*9
    bridges = [0]*9
    atoms = [0]*9
    total = 0
    for word in walk_tree(8):
        n = len(word)
        walks[n] += 1
        if n <= 6:
            span_unfold(word)
        h = profile(word)
        if not is_bridge(h):
            continue
        bridges[n] += 1
        c = cuts(h)
        require(c == extremum_cuts(h), "crossing characterization")
        if n and len(c) == 2:
            atoms[n] += 1
            partner = opposite(word)
            require(simple(partner) and is_bridge(profile(partner))
                    and len(cuts(profile(partner))) == 2, "reversed atom")
            require(opposite(partner) == word and
                    left_right(partner) == left_right(word)[::-1],
                    "transverse symmetry")
            total += inspect_atom(word, True)[0]
    require(walks == [1, 6, 30, 150, 726, 3534, 16926, 81390, 387966],
            "cubic enumeration")
    require(bridges[7] == 6573, "bridge count")
    for n in range(1, 9):
        require(bridges[n] == sum(atoms[k]*bridges[n-k]
                                  for k in range(1, n+1)), "renewal")
    print("cubic c[0..8]", *walks)
    print("bridge counts", *bridges)
    print("atom counts", *atoms)
    print("span recoveries", sum(walks[:7]), "spatial unfoldings", total)


def axial():
    # X encodes a level step. Projected words need not be spatially simple.
    number = total = maximum = 0
    for n in range(1, 13):
        for tail in product("YyX", repeat=n-1):
            word = "Y"+"".join(tail)
            y = profile(word)
            if is_bridge(y) and len(cuts(y)) == 2:
                number += 1
                count, d = inspect_atom(word, False)
                total += count
                maximum = max(maximum, d)
    require(maximum >= 3, "multi-descent test exercised")
    print("axial atoms through length 12", number, "selections", total,
          "max records", maximum)


def turn(word, b):
    y = profile(word)
    c = cuts(y)
    require(is_bridge(y) and len(c) == 4*b+1, "four blocks")
    x = profile(word, 0)
    peak = max(x)
    return next((k for k in range(c[b], c[3*b]+1) if x[k] == peak), None)


def join(v1, center, pivot, middle, v2, connector="X"):
    return (v1+center[:pivot]+middle+connector
            +center[pivot:].translate(RX)+v2)


def recover(out, c, d, b, start, reflect=True):
    right = out[d+1:]
    base = out[:c]+(right.translate(RX) if reflect else right)
    h = profile(base)
    require(is_bridge(h) and simple(base), "spliced bridge")
    times = cuts(h)
    low, high = times[start], times[start+4*b]
    options = [k for k in range(len(times)-4*b) if times[k] <= c <= times[k+4*b]]
    require(start in options and len(options) <= 4*b+1, "splice multiplicity")
    return base[:low], base[low:high], c-low, out[c:d], base[high:].translate(RX)


def check_join(parts, b):
    v1, center, pivot, middle, v2 = parts
    out = join(*parts)
    require(simple(out) and is_bridge(profile(out)), "joined bridge")
    c = len(v1)+pivot
    d = c+len(middle)
    k = len(cuts(profile(v1)))-1
    require(recover(out, c, d, b, k) == parts, "inverse join")
    return out, c, d


def turns_and_joins():
    seeds = ("Y", "YX", "Yx", "YZ", "Yz", "YYXyXYZ", "YYxyxYZ")
    alphabet = sorted(set(seeds).union(map(opposite, seeds)))
    for atom in alphabet:
        require(simple(atom) and is_bridge(profile(atom)) and
                len(cuts(profile(atom))) == 2, "test atom")
    trials = hits = cases = 0
    # The catalog is closed under the transverse involution.
    for blocks in product(alphabet, repeat=4):
        trials += 1
        center = "".join(blocks)
        pivot = turn(center, 1)
        if pivot is None:
            continue
        hits += 1
        for middle in ("X"*22+"Z", "X"*25+"y"+"X"*25):
            check_join(("Y"*84, center, pivot, middle, "Y"*80+"Z"), 1)
            cases += 1
    require(4*hits >= trials, "central maximum probability")
    print("central maximum", hits, "of", trials, "join inversions", cases)


def collision_bins():
    # Each family yields the SAME output and contains genuine ambiguities.
    b = 64
    for side in ("start", "end"):
        witnesses = []
        for p in range(7):
            if side == "start":
                center = "Y"*(2*b)+"X"*p+"Y"*(2*b)
                # At p=0 the earliest allowed maximum moves to the first quarter.
                if not p:
                    continue
                middle, v2 = "X"*(112-p), "Y"*256
            else:
                center = "Y"*b+"Yx"*p+"Y"*(3*b-p)
                middle, v2 = "X"*112+"XY"*(6-p), "Y"*(256+p)
            pivot = turn(center, b)
            witnesses.append(check_join(("Y"*256, center, pivot, middle, v2), b))
        require(len({w[0] for w in witnesses}) == 1, "shared output")
        coord = 1 if side == "start" else 2
        candidates = [w[coord] for w in witnesses]
        require(4 < len(set(candidates)) and
                max(candidates)-min(candidates) < b//4, "nontrivial time bin")
        key = min if side == "start" else max
        out, c, d = key(witnesses, key=lambda w: w[coord])
        x = profile(out[c:d], 0)
        require(all(t-c in extremum_cuts(x) for t in candidates),
                "bin implies global cuts")
        print("common-output", side, "positions", *sorted(candidates))
    # Move the central block while keeping the splice and output fixed.
    group = []
    for shift in range(-2, 3):
        loc = 2*b-shift
        center = "Y"*loc+"XX"+"Y"*(4*b-loc)
        group.append(check_join(("Y"*(256+shift), center, turn(center, b),
                                 "X"*112, "Y"*(256-shift)), b))
    require(len(set(group)) == 1, "fixed splice ambiguity")
    print("central block placements for one splice", len(group))



def projected(word, sign):
    return [y+sign*x for x, y, _ in points(word)]


def single_lines(z):
    lines = {}
    for t, (x, y) in enumerate(zip(z, z[1:])):
        if x != y:
            lines.setdefault(min(x, y), []).append(t)
    return {r: times[0] for r, times in lines.items() if len(times) == 1}


def diagonals(z):
    singles = single_lines(z)
    intervals = set()
    for r in range(z[-1]):
        if r in singles:
            continue
        ell = max(i+1 for i in range(len(z)-1)
                  if z[i] == r and z[i+1] == r+1)
        i = max(range(ell), key=lambda k: (z[k], k))
        j = min(range(i, len(z)), key=lambda k: (z[k], -k))
        require(0 < i < j < ell and z[i] > r >= z[j], "diagonal coverage")
        require(max(z[i+1:j+1]) < z[i] and min(z[j+1:]) > z[j],
                "diagonal strictness")
        intervals.add((i, j))
    return sorted(intervals)


def change(word, sign, selected, exchange=False):
    # Reflection in one projected coordinate or the orthogonal exchange.
    a = -sign if not exchange else sign
    table = str.maketrans("XYxy", "YXyx" if a == 1 else "yxYX")
    for i, j in selected:
        word = word[:i]+word[i:j].translate(table)+word[j:]
    return word


def subsets(r):
    return [a for k in range(len(r)+1) for a in combinations(r, k)]


def diagonal_cases(word, stats):
    zz = {s: projected(word, s) for s in (-1, 1)}
    families = {s: diagonals(zz[s]) for s in (-1, 1)}
    for s, z in zz.items():
        lines = single_lines(z)
        for a, b in combinations(sorted(r for r in lines if 0 <= r < z[-1]), 2):
            pair = [(lines[a], lines[b])]
            out = change(word, s, pair, True)
            require(simple(out) and projected(out, s) == z, "invariant exchange")
            require(change(out, s, pair, True) == word, "exchange inverse")
            w0 = max(map(abs, profile(word, 0)))
            if min(a, b-a, z[-1]-b) > 8*w0:
                require(is_bridge(profile(out)) and
                        s*profile(out, 0)[-1] >= b-a-5*w0, "wide image")
                stats["wide"] += 1
            stats["exchanges"] += 1
        # Maximal gaps of nonsingle lines. The decoder receives only the
        # lower endpoint, the number of marks and the largest allowed drop.
        p = 0
        while p < z[-1]:
            if p in lines:
                p += 1
                continue
            q = p+1
            while q < z[-1] and q not in lines:
                q += 1
            rec = [(i, j) for i, j in families[s] if p <= z[j] < z[i] <= q]
            for chosen in subsets(rec)[1:]:
                out = change(word, s, chosen)
                heights = projected(out, s)
                singles = single_lines(heights)
                cap = max(z[i]-z[j] for i, j in chosen)
                indexed = [singles[r] for r in sorted(singles) if r >= p]
                pool = indexed[:3*cap*len(chosen)]
                ranks = [pool.index(i) for span in chosen for i in span]
                require(ranks == sorted(set(ranks)), "marked line ranks")
                decoded = list(zip((pool[r] for r in ranks[::2]),
                                   (pool[r] for r in ranks[1::2])))
                require(change(out, s, decoded) == word, "mark decoder")
                stats["decodes"] += 1
            p = q

    if not any(families.values()):
        return
    for left, right in product(subsets(families[1]), subsets(families[-1])):
        if not (left or right):
            continue
        mid = change(word, 1, left)
        require(projected(mid, -1) == zz[-1], "other projection changed")
        out = change(mid, -1, right)
        require(out == change(change(word, -1, right), 1, left), "commutation")
        expected = sum(zz[s][i]-zz[s][j] for s, part in ((1, left), (-1, right))
                       for i, j in part)
        require(simple(mid) and simple(out) and is_bridge(profile(mid))
                and is_bridge(profile(out)), "diagonal simplicity")
        require(profile(out)[-1] == profile(word)[-1]+expected, "added gains")
        require(change(change(out, -1, right), 1, left) == word, "joint inverse")
        stats["pairs"] += 1
        if any(max(i, k) < min(j, ell) for i, j in left for k, ell in right):
            stats["overlap"] += 1


def diagonal_test():
    stats = Counter()
    for word in walk_tree(8):
        if word.startswith("Y") and is_bridge(profile(word)):
            diagonal_cases(word, stats)
    require(min(stats[k] for k in ("overlap", "wide", "decodes")) > 0,
            "nonvacuous diagonal tests")
    print("diagonal selections", stats["pairs"], "overlapping", stats["overlap"],
          "rank decodes", stats["decodes"])
    print("coordinate exchanges", stats["exchanges"], "wide cases", stats["wide"])


def window_test():
    number = 0
    for word in walk_tree(5):
        if len(word) != 5:
            continue
        # Exact comparisons of the root-average before and after grid
        # summation by parts and of the two half-window energies.
        seq = word+"Y"*4+word
        y = profile(seq)
        n = len(seq)
        for h in (2, 4, 6):
            test = [k*(n-k) if h <= k <= n-h else 0 for k in range(n+1)]
            lhs = sum(test[i]*(y[i+h]-y[i]) for i in range(n-h+1))
            rhs = sum(y[i]*((test[i-h] if i >= h else 0)-test[i])
                      for i in range(n+1))
            require(lhs == rhs, "grid summation")
            half = h//2
            slopes = [y[i+half]-y[i] for i in range(n-half+1)]
            x, z = slopes[:-half], slopes[half:]
            err = sum((a-b)**2 for a, b in zip(x, z))
            full = sum((y[i+h]-y[i])**2 for i in range(n-h+1))
            require(err+full == 2*sum(a*a+b*b for a, b in zip(x, z)),
                    "energy telescope")
            number += 1
    for n in range(1, 12):
        for h in range(1, n+1):
            for subset in subsets(range(n-h+1)):
                end = chosen = 0
                for i in subset:
                    if i >= end:
                        chosen += 1
                        end = i+h
                require(len(subset) <= h*chosen, "window packing")
    print("window identities", number, "greedy packing through n=11 OK")


def sign_test():
    # Scale d_0 to 3, grouped increments to nonnegative integers.
    limit = 3
    count = 0
    for mags in product(range(4), repeat=5):
        v = sum(x*x for x in mags)
        if v > 2*limit*limit:
            continue
        ok = opposing = 0
        for signs in product((-1, 1), repeat=len(mags)):
            running = 0
            largest = 0
            for x, s in zip(mags, signs):
                running += x*s
                largest = max(largest, abs(running))
            if largest <= 2*limit:
                ok += 1
                opposing += (running <= 0)
        size = 2**len(mags)
        require((size-ok)*4*limit*limit <= size*v, "maximal inequality")
        require(4*opposing >= size, "opposing sign")
        count += 1
    print("small squared-span sign families", count)


def rational_checks(power=3):
    # Divide J by bF and length bounds by Ka. K/(bF^2) >= 10^14.
    low = Q(10**14, 2*10**5)
    require(100001*8 <= low, "l <= J/8")
    require(low/32 > 10*1000 and low/8 > 100*1000, "depth and width")
    require(Q(1001, 10**14)+Q(2000, 10**5) < Q(1, 8), "outer height")
    eps = Q(1, 10**6)
    require(15*eps <= Q(1, 1000) and 60*eps*8 <= Q(1, 50),
            "two cone coefficients")
    # The two possible extreme signs of h enter only via |h|.
    slope = Q(1, 50)
    pad = Q(1, 1000)
    require((1+slope)*pad < Q(1, 2) and slope**2 < 1,
            "adjacent cone contradiction")
    require((5+pad)/(1-slope) < 10 and Q(100, 8) > 10,
            "endpoint localization")
    h_over_R = slope+pad/100
    require(slope*(h_over_R+Q(1, 100))+pad/100 < 1, "turn separation")
    require(2*pad/100+slope*h_over_R < 1, "outer separation")
    # Independent check of F and m powers using (T,t,m,F) monomials.
    b = (0, 1, -1, 2)
    residual = tuple(3*x+y for x, y in zip(b, (0, 0, 3, 8)))
    require(residual == (0, 3, 0, 14), "mass exponent cancellation")
    # Leading power in S is the cube of D_0. The direct induction does
    # not pay the extra 3/2 (from the independent renewal comparison).
    # The marking exponent is proportional to g/(200 D_0^3).
    # Compare it to n/S even when D_0 is large.
    for d in (1, 8, 128, 4096, 65536):
        require(Q(1, 200*d**3) >= Q(2, 10**6*d**power),
                "marking exponent")
    require(Q(9, 2)**730 < 3**1000 < Q(9, 2)**731, "earlier exponent")
    v = Q(2)
    for j in range(1, 81):
        delta = Q(1, (j+3)**2)
        old = v
        v /= 3*(1-delta)**2
        u = (1-delta)*v
        require(0 < v < old and v <= 1 and old == 3*(1-delta)*u,
                "speed induction")
        require((3-2*delta)*u >= old and 12*v >= 3*old,
                "long descent and span")
        # Telescoping product of 1-1/k^2, with k starting at four.
        require(v*3**j == 2*Q(4*(j+3), 3*(j+4))**2, "speed product")
        e = delta/10**6
        tau = delta/100
        require(100*e**6+60100*e**4 < Q(1, 10**9), "concentration")
        require(2*e < Q(9, 10)*tau/100, "transverse tolerance")
        require(1-delta/2-e >= (1-delta)*(1+e), "height tolerance")
        require(1-delta/2-(1-delta/4)*(1-e**12) < -delta/5,
                "tilt slack")
        require(3*delta*u >= 262*tau*v, "diagonal gain")
    for d in range(1, 18):
        for p in range(1, 9):
            require(comb(3*d*p, 2*p) <= (25*d*d)**p, "inverse subset costs")
    print("geometry, powers, 80 speed steps, 136 subset bounds OK")
    print("log power 1, prior comparison strictly between 730/1000 and 731/1000")


def shell_checks():
    count = 0
    for z in (Q(1, 6), Q(1, 5), Q(1, 3)):
        for p in (20, 101, 550):
            for r in (6, 10, 20):
                ratios = []
                for i in range(-5, 6):
                    ratio = Q(comb(p+r, r+i+1), comb(p+r, r+i))*z**2
                    require(ratio == z**2*(p-i)/(r+i+1), "slot ratio")
                    ratios.append(ratio)
                    count += 1
                require(all(x > y for x, y in zip(ratios, ratios[1:])),
                        "ratio monotonicity")
                require(ratios[5] >= 1 or 1/ratios[4] > 1, "direction")
    print("two-pattern shell ratios", count)


def negative_controls():
    # Reject only the intended failed assertion, never an arbitrary exception.
    failed = []

    def reject(label, reason, operation):
        try:
            operation()
        except AssertionError as err:
            if str(err) != reason:
                raise
            failed.append(label)
            print("REJECT", label)
            return
        raise AssertionError("mutation survived: "+label)

    def changed_bridge():
        require(is_bridge(profile("YX"), strict_top=True), "tied top")

    def changed_reversal():
        word = "YX"
        bad = word[::-1].translate(TRANS)
        require(is_bridge(profile(bad)), "lost initial step")

    def dropped_edge():
        # A terminal y-step in a horizontal bridge is permitted.
        # The next Y without a connector immediately retraces it.
        parts = ("Y"*20, "YYYY", 1, "X"*12+"y", "Y"*20)
        check_join(parts, 1)
        require(simple(join(*parts, connector="")), "missing edge")

    def dropped_reflection():
        # Use a genuine four-atom central bridge with a nontrivial second arm.
        center = "YYXYxY"
        parts = ("Y"*12, center, turn(center, 1), "X"*13, "Y"*14)
        out, c, d = check_join(parts, 1)
        require(recover(out, c, d, 1, 12, reflect=False) == parts,
                "missing reflection")

    atom = "YYXyXY"
    selected = tuple(records(profile(atom)))
    out = flip(atom, selected)
    check_image(atom, selected, out)
    reject("strict terminal maximum", "tied top", changed_bridge)
    reject("reverse including mandatory up-step", "lost initial step", changed_reversal)
    reject("omit extra x-edge", "missing edge", dropped_edge)
    reject("omit suffix reflection", "missing reflection", dropped_reflection)
    reject("gain one instead of two", "height gain",
           lambda: check_image(atom, selected, out, gain=1))
    reject("two singleton slabs per drop", "new singleton bound",
           lambda: check_image(atom, selected, out, bound=2))

    def wrong_sign():
        witness = "YYZyXY"
        spans = diagonals(projected(witness, 1))
        require(spans == [(3, 4)], "test descent")
        distorted = change(witness, 1, spans, exchange=True)
        require(projected(distorted, -1) == projected(witness, -1),
                "complement projection")

    reject("use exchange sign for descent", "complement projection", wrong_sign)
    reject("use quadratic speed denominator", "marking exponent",
           lambda: rational_checks(power=2))
    require(len(failed) == 8, "negative coverage")
    print("negative controls rejected", len(failed), "of 8")


def main():
    print("PC-15461 finite exact checks")
    cubic()
    axial()
    diagonal_test()
    window_test()
    turns_and_joins()
    collision_bins()
    sign_test()
    rational_checks()
    shell_checks()
    negative_controls()
    print("PASS finite checks only")


if __name__ == "__main__":
    main()
