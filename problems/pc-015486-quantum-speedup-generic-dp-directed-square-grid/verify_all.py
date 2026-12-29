"""Finite exact checks for PC-15486. No files, network, randomness or workers."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt

UNIT = 1 << 96
rejected = []


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def negative(name, test, expected):
    """A control passes only on the particular failed assertion intended."""
    try:
        test()
    except AssertionError as exc:
        if exc.args != (expected,):
            raise
        rejected.append(name)
        print("REJECT", name)
        return
    raise AssertionError("surviving mutation " + name)


def sqrt_bounds(x):
    """Enclose sqrt(x) in integer units of 2**-96."""
    x = Q(x)
    n, d = x.numerator * UNIT**2, x.denominator
    lo = isqrt(n // d)
    hi = lo + int(lo * lo * d != n)
    require(lo**2 * d <= n <= hi**2 * d, "outward rounding")
    return lo, hi


def height(word):
    total = high = low = 0
    for b in word:
        total += 2 * b - 1
        high = max(high, total)
        low = min(low, total)
    return low, high, total


def tent(B, j):
    return max(0, B + 1 - abs(j))


def parts(q, j, wrong=False):
    l = q // 2
    return l + j, (l if wrong else q - l) - j


def check_splits(B, wrong=False):
    Z = sum(tent(B, j)**2 for j in range(-B, B+1))
    require(3 * Z == (B+1)*(2*(B+1)**2 + 1), "tent norm")
    overlap = sum(tent(B, j)*tent(B, j+1) for j in range(-B, B+1))
    require(Z - overlap == B + 1, "tent shift")
    loss = Q(3, 4*(B+1)**2 + 2)
    require((1-loss)**(B*B) >= Q(1, 4), "linear regime")
    for q in range(-2*B, 2*B):
        for j in range(-B, B+1):
            l, r = parts(q, j, wrong)
            require(l+r == q, "split total")
            require(max(abs(l), abs(r)) <= 2*B, "child range")
        # Match each unchanged half by its label, separately for each side.
        w = 0
        for side in (0, 1):
            table = {}
            for j in range(-B, B+1):
                labels = parts(q+1, j)
                table[labels[1-side]] = (labels[side], tent(B, j))
            for j in range(-B, B+1):
                labels = parts(q, j)
                key = labels[1-side]
                if key in table:
                    changed, coeff = table[key]
                    require(changed == labels[side]+1, "adjacent child")
                    w += coeff * tent(B, j)
        require(Q(w, Z) == 2*(1-loss), "two overlap factors")
        require((4*B-q)*(4*B+q+1) >= 4*B*B, "base bound")


@lru_cache(None)
def weight16(mask):
    """Direct squared amplitude for the 16-bit, B=1 construction."""
    l = (mask & 255).bit_count() - 4
    r = (mask >> 8).bit_count() - 4
    j = l - (l+r)//2
    if abs(l+r) > 2 or abs(j) > 1:
        return Q(0)
    return Q(tent(1, j)**2, 6*comb(8, l+4)*comb(8, r+4))


def direct_vectors():
    norms = [Q(0) for _ in range(5)]
    edges = [0]*4
    sums = [[0, 0] for _ in range(4)]
    roots = {}
    count = 0
    for mask in range(1 << 16):
        p = weight16(mask)
        if not p:
            continue
        count += 1
        q = mask.bit_count()-8
        norms[q+2] += p
        word = tuple((mask >> i) & 1 for i in range(16))
        low, high, total = height(word)
        require(-12 <= low <= high <= 12 and total == 2*q, "support height")
        low, high, total = height((1,)*12 + word + (0,)*12 + (1, 0))
        require((0 <= low <= high <= 24 and total == 0) == (q == 0),
                "Dyck padding")
        if q == 2:
            continue
        for i in range(16):
            if (mask >> i) & 1:
                continue
            neighbor = mask ^ (1 << i)
            u = weight16(neighbor)
            if not u:
                continue
            require((neighbor ^ (1 << i)) == mask, "matching inverse")
            z = p*u
            if z not in roots:
                roots[z] = sqrt_bounds(z)
            bounds = roots[z]
            edges[q+2] += 1
            for s in (0, 1):
                sums[q+2][s] += bounds[s]
    require(norms == [1]*5, "unit vectors")
    print("PASS 16-bit enumeration, supported words", count,
          "adjacent edges", sum(edges))
    return sums


def check_bilinear(sums, wrong=False):
    # Evaluate the child incidence forms analytically using a separate loop.
    for q in range(-2, 2):
        estimate = [Q(0), Q(0)]
        for i, j in product(range(-1, 2), repeat=2):
            x = parts(q, i)
            y = parts(q+1, j)
            for side in (0, 1):
                if x[1-side] != y[1-side]:
                    continue
                u = x[side]
                coeff = Q(tent(1, i)*tent(1, j), 6)
                if wrong and i != j:
                    coeff = 0
                bnd = sqrt_bounds((4-u)*(5+u))
                for s in (0, 1):
                    estimate[s] += coeff*bnd[s]
        a, b = sums[q+2]
        require(max(a, estimate[0]) <= min(b, estimate[1]),
                "bilinear intervals")
        require(b-a < (1 << 20) and a > 3*UNIT, "bilinear precision")


def check_products():
    # Two-bit words 01,10 pass, 11 fails. Enumerate all tensor edges.
    total = 0
    for p in range(1, 7):
        or_edges = parity_edges = 0
        for x in product((1, 2, 3), repeat=p):
            k = sum(v != 3 for v in x)
            by_bit = set()
            for j, v in enumerate(x):
                for y in (1, 2, 3):
                    flip = y ^ v
                    if flip not in (1, 2):
                        continue
                    require((j, flip) not in by_bit, "filtered matching")
                    by_bit.add((j, flip))
                    k2 = k + (y != 3) - (v != 3)
                    require((k-k2) % 2 == 1, "parity cut")
                    or_edges += int(k == 0 and k2 == 1)
                    # Each word has product amplitude 2^(-p/2-k/2).
                    # Divide the quadratic form by sqrt(2) before summing.
                    parity_edges += Q(1, 2**(p+(k+k2+1)//2))
                    total += 1
        require(or_edges == 2*p and parity_edges == p, "product forms")
    print("PASS OR and parity matrices, directed entries", total)


def centers(n, m, H):
    s = n-m
    return tuple(range(s % 2, s-H+1, 2*H+2))


def grid(n, H, words, fault=""):
    """Materialize reachable vertices by ordinary Cartesian grid DP."""
    m = len(words[0])
    s = n-m
    ports = centers(n, m, H)
    require(len(ports) == len(words), "port count")

    def edge(i, j, di, dj):
        t, z, step = i+j, i-j, di-dj
        if t < s-1 or t > n:
            return True
        if t == s-1:
            return fault == "entry" or z+step in ports
        if t == n:
            return fault == "exit" or z in ports
        for c, w in zip(ports, words):
            if abs(z-c) <= H and abs(z+step-c) <= H:
                return step == 2*w[t-s]-1
        return False

    reach = [[False]*(n+1) for _ in range(n+1)]
    reach[0][0] = True
    for i in range(n+1):
        for j in range(n+1):
            if reach[i][j]:
                if i < n and edge(i, j, 1, 0):
                    reach[i+1][j] = True
                if j < n and edge(i, j, 0, 1):
                    reach[i][j+1] = True
    return reach[n][n], tuple(reach[(n+c)//2][(n-c)//2] for c in ports)


def check_grid(n, H, words, fault=""):
    bits = tuple(-H <= lo and hi <= H and total == 0
                 for lo, hi, total in map(height, words))
    ok, front = grid(n, H, words, fault)
    require(ok == any(bits), "corner")
    require(front == bits, "frontier")


def check_grids():
    count = 0
    for n, H in ((10, 1), (11, 1), (12, 2), (13, 2)):
        for pair in product(product((0, 1), repeat=4), repeat=2):
            check_grid(n, H, pair)
            count += 1
    words = [(0, 1)*8, (1,)*8 + (0,)*8, (0, 1)*7 + (1, 1)]
    for pair in product(words, repeat=2):
        check_grid(54, 12, pair)
        count += 1
    print("PASS Cartesian reachability and frontier, grids", count)


def weighted_grid(n, M, H, words, diag, fault=""):
    """Full shortest-path computation, without projecting onto tracks."""
    W = M-1
    b = 1 if fault == "spacing" else (H+W-1)//W
    m = len(words[0])
    require(len(words) == 1+n//b, "track count")
    for lo, hi, _ in map(height, words):
        require(-H <= lo and hi <= H, "track promise")
    dist = [[(2*n+1)*M]*(n+1) for _ in range(n+1)]
    dist[0][0] = 0
    for i in range(n+1):
        for j in range(n+1):
            if i:
                cost = (words[j//b][i-1] if j % b == 0 else 1) if i <= m else 0
                dist[i][j] = min(dist[i][j], dist[i-1][j]+cost)
            if j:
                cost = W if 0 < i < m else 0
                dist[i][j] = min(dist[i][j], dist[i][j-1]+cost)
            if diag and i and j:
                cost = 0 if fault == "diagonal" else M
                dist[i][j] = min(dist[i][j], dist[i-1][j-1]+cost)
    require(dist[n][n] == min(map(sum, words)), "track minimum")


def check_costs():
    count = 0
    for n, M, H, m in ((4, 2, 2, 4), (4, 3, 2, 2), (8, 2, 4, 4)):
        pool = [w for w in product((0, 1), repeat=m)
                if max(height(w)[1], -height(w)[0]) <= H]
        b = (H+M-2)//(M-1)
        for words in product(pool, repeat=1+n//b):
            for diag in (False, True):
                weighted_grid(n, M, H, words, diag)
                count += 1
    print("PASS weighted grids including optional diagonals, cases", count)


def clip(x, a):
    return max(-a, min(a, x))


def scores(maxima, a, wrong=False):
    u = clip(maxima[2] - maxima[0], a)
    return (0, u, 0, u if wrong else -u)


def check_probes(wrong=False):
    count = 0
    for M in product(range(-2, 3), repeat=4):
        for a in (1, 2, 4):
            s = scores(M, a, wrong)
            require(sum(s) == 0, "probe centering")
            if abs(M[2]-M[0]) > a-1:
                require(max(M)-min(M[0], M[2]) > a-1, "designated drop")
            for child, inc, shift in product(range(4), (1, 2, 3), (0, 1)):
                # In the chosen child the maximum may only see part of the step.
                changed = tuple(v - 3 + inc*(idx > child)
                                + shift*(idx == child) for idx, v in enumerate(M))
                gain = scores(changed, a)[child] - s[child]
                required = int(child == 1 and abs(M[2]-M[0]) <= a-1)
                require(gain >= required, "clean-node inequality")
                count += 1
    return count


def maximum(event, start, length):
    """Maximum of a sparse prefix-sum vector on a nonempty leaf interval."""
    value = sum(change for pos, change in event if pos <= start)
    ans = value
    for pos, change in event:
        if start < pos < start+length:
            value += change
            ans = max(ans, value)
    return ans


def check_long_paths():
    # Work on intervals of a huge implicit tree, storing only 1 to 3 jumps.
    k = 1024
    length = 4**k
    a = 1 + Q(512*3, k)
    trials = 0
    for digits in ("0123", "1111", "3333", "1031", "3023"):
        suffix = int((digits*(k//4))[1:], 4)
        for num in (1, 2, 3):
            for cols in combinations(range(4), num):
                for jumps in product((-1, 1), repeat=num):
                    if sum(jumps) <= 0:
                        continue
                    event = tuple((j*(length//4)+suffix, step)
                                  for j, step in zip(cols, jumps))
                    require((1+2*a)*num <= Q(k, 32), "sparse hypothesis")
                    start, size = 0, length
                    bad = turns = saturated = score = 0
                    for _ in range(k):
                        size //= 4
                        groups = [[] for _ in range(4)]
                        for pos, change in event:
                            if start <= pos < start+4*size:
                                groups[(pos-start)//size].append(change)
                        child = next(j for j, g in enumerate(groups) if sum(g) > 0)
                        bad += int(sum(bool(g) for g in groups) > 1)
                        maxima = [maximum(event, start+j*size, size) for j in range(4)]
                        turns += int(child == 1)
                        saturated += int(abs(maxima[2]-maxima[0]) > a-1)
                        score += scores(maxima, a)[child]
                        start += child*size
                    require((start, 1) in event and bad < num, "sparse descent")
                    require(turns < k//8 or saturated >= k//32 or abs(score) >= k//64,
                            "exceptional position")
                    trials += 1
    return trials


def check_parameters():
    # Integer k^1/4 and dyadic beta. No floating-point logarithms.
    trials = 0
    for power in range(10, 25):
        k = 2**(4*power)
        for j in range(1, 3*power+1):
            beta = Q(1, 2**j)
            r = 2**j
            R = beta*(2**(6*power))+2*r
            a = 1+512*R/k
            require((1+2*a)*r <= Q(k, 32), "list parameters")
            require(Q(k, 1)/a**2 >= Q(min(k, r*r), 2048**2), "rate comparison")
            require(Q(k, 8)-Q(k, 32)-r-2*a*r >= Q(k, 16), "score gap")
            trials += 1
    require(min(Q(1, 8)**2, Q(3, 512)**2, Q(1, 64)**2)/2
            >= Q(1, 131072), "tail constant")
    for exponent in range(14, 257):
        n = 2**exponent
        B = isqrt(exponent)+1
        d = (n//(16*B)).bit_length()-1
        m, H = 8*B*2**d, 8*B+4*B*d
        s = n-m
        p = (s-H-s % 2)//(2*H+2)+1
        require(n < 4*m <= 2*n and d <= B**2, "length choice")
        require(p >= 1 and s % 2+(p-1)*(2*H+2)+H <= s, "embedding size")
        require(p*m*(H+1) <= n*n, "area budget")
    return trials


def check_remainder():
    """Test the prefix decomposition with irregular retained times."""
    m, block = 7, 2
    cases = 0
    for omit in range(1 << m):
        kept = [i for i in range(m) if not (omit >> i) & 1]
        for count in range(1, min(len(kept), 3)+1):
            for sites in combinations(kept, count):
                for signs in product((-1, 1), repeat=count):
                    e = dict(zip(sites, signs))
                    for t in range(m):
                        if not sum(v for i, v in e.items() if i <= t):
                            continue
                        prefix = [i for i in kept if i <= t]
                        end = len(prefix)//block*block
                        full = [prefix[i:i+block] for i in range(0, end, block)]
                        residual = prefix[end:]
                        require(any(i in e for i in residual) or
                                any(sum(e.get(i, 0) for i in group) for group in full),
                                "prefix witness")
                        cases += 1
    return cases


def check_search(fault=False):
    """Use rational per-index amplitudes scaled by sqrt(N)."""
    cases = 0
    for p in range(1, 49):
        n = 2*p
        k = 1+isqrt(4*n-1)
        for v in range(p+1):
            good = bad = Q(1)
            prob = Q(0)
            for _ in range(k):
                require(v*good**2 + (n-v)*bad**2 == n, "search normalization")
                prob += v*good**2/n
                if not fault:
                    good = -good
                mean = (v*good+(n-v)*bad)/n
                good, bad = 2*mean-good, 2*mean-bad
            prob /= k
            require((v == 0 and prob == 0) or
                    (v > 0 and prob >= Q(3, 8) and (1-prob)**3 < Q(1, 3)),
                    "search probability")
            cases += 1
    for m in range(1, 65):
        for length in range(m+1):
            probes = sum(min(j, length) for j in range(1, m+1))
            require(2*probes >= m*length, "classical stopping bound")
    return cases


def controls(sums):
    negative("floor on both split halves", lambda: check_splits(2, True),
             "split total")
    negative("drop shifted tent products", lambda: check_bilinear(sums, True),
             "bilinear intervals")
    words = ((1, 1, 0, 1),)*2
    for gate in ("entry", "exit"):
        negative("open every " + gate, lambda: check_grid(12, 2, words, gate),
                 "corner")
    pool = ((0, 0, 1, 1),) + ((1, 1, 0, 0),)*4
    negative("underprice track changes",
             lambda: weighted_grid(4, 2, 2, pool, False, "spacing"),
             "track minimum")
    negative("free diagonal shortcuts",
             lambda: weighted_grid(4, 2, 2, ((1, 0, 1, 0),)*3, True, "diagonal"),
             "track minimum")
    negative("equal probe signs", lambda: check_probes(True), "probe centering")
    negative("omit success phase flip", lambda: check_search(True),
             "search probability")
    require(len(rejected) == 8, "control count")


def main():
    print("PC-15486 | finite exact checks | square-root scale 2^-96")
    for B in range(1, 33):
        check_splits(B)
    print("PASS tent splits, all adjacent labels, B from 1 through 32")
    sums = direct_vectors()
    check_bilinear(sums)
    print("PASS direct and recursive incidence forms, 4 intersecting interval pairs")
    check_products()
    check_grids()
    check_costs()
    print("PASS local probe cases", check_probes())
    print("PASS sparse descents at depth 1024", check_long_paths())
    print("PASS dyadic parameter cases", check_parameters(), "and 243 grid sizes")
    print("PASS irregular prefix witnesses", check_remainder())
    print("PASS exact quantum search cases", check_search(),
          "and classical stopping bound through length 64")
    controls(sums)
    print("PASS all finite checks and", len(rejected), "expected rejections")


if __name__ == "__main__":
    main()
