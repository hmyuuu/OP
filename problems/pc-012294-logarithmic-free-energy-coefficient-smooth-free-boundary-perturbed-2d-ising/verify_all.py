"""Exact finite certificates for PC-12294. No external data or floating point."""
from fractions import Fraction as F
from math import isqrt, prod


class Rejected(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise Rejected(reason)


def reject(name, operation, expected):
    try:
        operation()
    except Rejected as exc:
        if str(exc) != expected:
            raise
        print("REJECT", name, "-", exc)
        return
    raise Rejected("undetected mutation " + name)


def constants(lam=F(1, 128), nn=1):
    # log cosh(s)/s increases. At s0, log(1+x) >= x/(1+x).
    s0 = F(1, 8)
    require(s0 * (4 + 4 * lam) < 1, "magnetization contraction")
    x = s0 * s0 / 2
    margin = (2 - nn) * x / (1 + x) - 4 * lam * s0
    require(margin > 0, "no positive loss bound")
    require(margin == F(127, 33024), "wrong uniform constant")
    return margin


def hits(k, step=2):
    # Enumerate all hitting columns by divisibility. For levels l>k
    # the index must be a multiple of 9^(l-k). None survive l>2k.
    n = 9**k
    columns = {0}
    for level in range(2, 2*k+1):
        stride = 9**max(0, level-k)
        for m in range(stride, 3**level + 1, stride):
            columns.add(step*m*n // 9**level)
    require(all(0 <= i < n//2 and i % 2 == 0 for i in columns),
            "hit outside even columns")
    require(len(columns) == 3**k + 3**(k-1) - 2, "hit count")
    require(set(range(2, 2*3**k + 1, 2)) <= columns, "missing current level")
    return columns


# Closed rational intervals. Only multiplication of nonnegative intervals
# is needed, apart from the subtraction implemented in sub().
def point(x):
    return F(x), F(x)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[1], a[1]-b[0]


def mul(a, b):
    require(a[0] >= 0 and b[0] >= 0, "interval sign")
    return a[0]*b[0], a[1]*b[1]


def inverse(a):
    require(a[0] > 0, "inverse domain")
    return 1/a[1], 1/a[0]


def root(q):
    d = 1 << 80
    u = isqrt((q.numerator*d*d)//q.denominator)
    lo, hi = F(u, d), F(u+1, d)
    require(lo**2 <= q < hi**2, "sqrt enclosure")
    return lo, hi


def exp_neg(q):
    require(q >= 0, "exponential domain")
    if q >= 64:
        return F(0), F(1, 2**64)  # e>2
    # Exponential of q by positive Taylor series. Enclose the
    # omitted terms by a geometric progression and reciprocate.
    term = total = F(1)
    for j in range(1, 257):
        term *= q/j
        total += term
    ratio = q / 258
    tail = (term*q/257) / (1-ratio)
    return inverse((total, total+tail))


def theta(z):
    q = 1/z - 1/(1-z)
    p = exp_neg(abs(q))
    y = inverse(add(point(1), p))
    return mul(p, y) if q >= 0 else y


def finite_peaks(n):
    # Beyond level 5 the entire tail is closer to zero than a
    # known peak strictly below the first positive grid column.
    require(n == 81 and F(2, 3**6) < F(4, 9**3) < F(1, n),
            "unresolved central gaps")
    peaks = {F(-1, 2), F(0), F(1, 2)}
    for l in range(2, 6):
        peaks.update(F(2*m, 9**l) for m in range(1, 3**l + 1))
    return sorted(peaks)


def height(x, r, peaks):
    # Return h, whether h=0, and the exact central gap exponent if any.
    if abs(x) <= F(1, 2):
        if x in peaks:
            return point(0), True, None
        left = max(u for u in peaks if u < x)
        right = min(v for v in peaks if v > x)
        q = 1 / ((x-left)*(right-x))
        return exp_neg(q), False, q
    factor = point(1) if abs(x) >= F(3, 4) else theta(4*abs(x)-2)
    return mul(sub(point(2), r), factor), False, None


def floor(q):
    return q.numerator // q.denominator


def ceil(q):
    return -floor(-q)


def strict_cell(interval, tol):
    j = floor(interval[0])
    require(j+tol < interval[0] <= interval[1] < j+1-tol,
            "uncertified integer cell")
    return j


def certify_motion(n, p, max_q):
    # Compare at t=n +/- 2^-p using exponent inequalities only.
    # For |i| <= n-1, |t-n|<1/4, D=sqrt(t^2-i^2)>1.
    # Central h' is bounded by 2 from exp(u)>=u^2/2.
    # On 0<z<=1/2, theta' <= e^2 exp(-1/z)(z^-2+4)
    # <= 9(2+4), and use symmetry on the other half.
    # In the transition |r'|<2. In the ellipse |r'|=|i|/D.
    require((n-F(1, 4))**2 - (n-1)**2 > 1, "side clearance")
    require(F(3, 4)**2 < 4*(1-F(3, 4)**2), "transition slope")
    slope = max(2, 2+2*4*9*(2+4), n)
    # U=t-cth(i/t), lower=U-2cD. Here h<=2, c<2.
    require(1+2*(2+slope)+4*(n+1) < 2**11, "motion derivative")
    # At |i|=n the two heights for t>n move by <128 sqrt(t-n).
    require(4**2 * (2*n+1) < (128-5)**2, "ellipse motion")
    require(p > 2*(60+7) and p > 60+11, "ordinary rounding margin")
    # Central nonhits satisfy n-U=nc exp(-q)>2^(-2 ceil(q)), since e<4.
    require(p > 2*ceil(max_q)+11, "tiny gap margin")
    # At a hit h(i/(n+eps)) <= 2 eps^2 since w<=distance<=eps.
    require(4*(n+1) < 2**10 and p > 10, "crossing sign")


def crossing(p=100_000_000):
    n = 81
    tol = F(1, 2**60)
    c0 = 1259921049894873164
    c = F(c0, 10**18), F(c0+1, 10**18)
    require(1 < c[0]**3 < 2 < c[1]**3 < 8, "cube root enclosure")
    peaks = finite_peaks(n)
    before, entering = set(), set()
    exponents = [F(0)]
    # The two possible extra columns have no integer row at t=n+eps.
    strict_cell(sub(point(n), mul(point(2*n), c)), tol)
    for i in range(1-n, n):
        x = F(i, n)
        r = root(1-x*x)
        h, is_peak, q = height(x, r, peaks)
        high = sub(point(n), mul(point(n), mul(c, h)))
        low = sub(high, mul(point(2*n), mul(c, r)))
        first = strict_cell(low, tol) + 1
        if is_peak:
            require(high == point(n) and abs(x) <= F(2, 9), "top hit")
            last = n-1
            entering.add((i, n))
        elif q is not None and high[0] > n-1+tol and high[1] <= n:
            # A coarse interval may touch n. Strict positivity and
            # the exponent check certify the distance from that integer.
            exponents.append(q)
            last = n-1
        else:
            last = strict_cell(high, tol)
        before.update((i, j) for j in range(first, last+1))
    certify_motion(n, p, max(exponents))
    require(entering == {(i, n) for i in hits(2)}, "crossing list")
    return before, entering, max(exponents)


def check_tips(before, entering, claimed_change):
    require(not before & entering, "overlap")
    after = before | entering
    require(len(after)-len(before) == claimed_change, "actual site count")
    for i, j in sorted(entering):
        nbr = {(i+1, j), (i-1, j), (i, j+1), (i, j-1)}
        diag = {(i+x, j+y) for x in (-1, 1) for y in (-1, 1)}
        require(nbr & after == {(i, j-1)}, "nearest neighbors")
        require(not diag & entering and len(diag & before) <= 4,
                "mutual diagonal edge")


def counts_masks():
    # Sample (7) on a graph patch. Count by row membership and
    # independently by only the shifted endpoint ceiling sums.
    # f(x)=x^2/8, 0<=x<=1. Extremizers are (0,0), (1,1).
    inside = [(0, 0), (1, -1)]
    outside = [(1, 1), (0, 2)]
    result = []
    for t in (F(81), F(301, 2), F(729)):
        n = floor(t)
        def graph(i):
            return F(i*i, 8)/t
        for ties in (False, True):
            def black(i, j):
                return j <= graph(i) if ties else j < graph(i)
            counted = 0
            for i in range(n):
                h = floor(graph(i))
                for j in range(h-3, h+2):
                    counted += (all(black(i+x, j+y) for x, y in inside)
                                and not any(black(i+x, j+y) for x, y in outside))
            rnd = floor if ties else ceil
            expected = n + rnd(graph(0))-rnd(graph(n))
            require(counted == expected, "shift cancellation")
            result.append(counted)
    return result


def bonds(sites):
    # Couplings in units of the diagonal strength.
    result = []
    for i, (x, y) in enumerate(sites):
        for j, (a, b) in enumerate(sites[:i]):
            d2 = (x-a)**2 + (y-b)**2
            if d2 in (1, 2):
                result.append((i, j, 128 if d2 == 1 else 1))
    return result


def edges_of(edges, mask):
    return [(i, j, w) for i, j, w in edges if mask >> i & mask >> j & 1]


def enumerate_system(n, edges, mask, num=151, den=150):
    # At s=64 log(num/den), lambda=1/128, the bond weights
    # (num^w,den^w) are a constant times (exp(K),exp(-K)).
    # The same constant multiplies all spin assignments.
    selected = edges_of(edges, mask)
    factors = [(i, j, num**w, den**w) for i, j, w in selected]
    z, sums = 0, [0]*len(factors)
    for spin in range(1 << n):
        if spin & ~mask:
            continue
        weight = 1
        signs = []
        for i, j, a, b in factors:
            diff = ((spin >> i) ^ (spin >> j)) & 1
            weight *= b if diff else a
            signs.append(1 - 2*diff)
        z += weight
        for l, sign in enumerate(signs):
            sums[l] += sign * weight
    return z, {edge: F(numer, z) for edge, numer in zip(selected, sums)}


def even_sum(edges, num=151, den=150, include_odd=False):
    # Independent high-temperature expansion of the integer partition sum.
    data = [((1 << i) | (1 << j), num**w+den**w, num**w-den**w)
            for i, j, w in edges]
    result = count = 0
    for pick in range(1 << len(edges)):
        parity, weight = 0, 1
        for l, (bits, even, odd) in enumerate(data):
            if pick >> l & 1:
                weight *= odd
                parity ^= bits
            else:
                weight *= even
        if parity == 0 or include_odd:
            result += weight
            count += 1
    return result, count


def finite_ising(include_odd=False, root_share=F(1, 2)):
    sites = [(x, y) for y in range(2) for x in range(3)]
    n, full = len(sites), (1 << len(sites))-1
    edges = bonds(sites)
    z, corr = enumerate_system(n, edges, full)
    poly, even_count = even_sum(edges, include_odd=include_odd)
    require((z << len(edges)) == (poly << n), "even-subgraph identity")
    require(even_count == 2**(len(edges)-n+1), "even-subgraph dimension")
    require(poly >= prod(151**w+150**w for i, j, w in edges),
            "empty subgraph bound")
    # Verify the differential seam comparison before the infinite-volume
    # limit, for every proper nonempty A. Energies are in diagonal units.
    systems = {a: enumerate_system(n, edges, a)[1] for a in range(1, full)}
    for a in systems:
        b = full ^ a
        seam = left = right = 0
        for edge in edges:
            i, j, w = edge
            g = corr[edge]
            ga = systems[a].get(edge, 0)
            gb = systems[b].get(edge, 0)
            require(g >= ga+gb >= 0, "free volume monotonicity")
            m = (a >> i & 1) + (a >> j & 1)
            seam += w*(g-ga-gb)
            left += root_share*m*w*(g-ga)
            right += root_share*(2-m)*w*(g-gb)
        require(0 <= left <= seam and 0 <= right <= seam and left+right == seam,
                "seam derivative split")
    # Sum two separated new spins exactly conditional on every base state.
    both = bonds(sites + [(0, 2), (2, 2)])
    added = [e for e in both if e[0] >= n]
    require(len(added) == 4 and all(j < n for i, j, w in added),
            "two-tip geometry")
    a, b = 151, 150
    total = 0
    for spin in range(1 << n):
        def prod_for(state, edgeset):
            result = 1
            for i, j, w in edgeset:
                different = ((state >> i) ^ (state >> j)) & 1
                result *= (b if different else a)**w
            return result
        summed = sum(prod_for(spin | (bits << n), added) for bits in range(4))
        require(summed <= ((a**128+b**128)*a)**2, "conditional tip bound")
        total += summed * prod_for(spin, edges)
    require(total == enumerate_system(n+2, both, (1 << (n+2))-1)[0],
            "conditional spin sum")
    return even_count, len(systems), 1 << n


def star_checks(reverse_four=False):
    # Choose exp(K) rational. Verify the four-corner decomposition
    # after exponentiating eight times the log identity.
    z = F(101, 100)
    a = (z**2 + z**-2)/2
    u8 = 2*a**2-1
    v8 = u8/a**4
    constant8 = u8*a**4
    require(a**2 < u8 < a**4 and (2*a-1)**2 > u8,
            "partial star comparison")
    if reverse_four:
        v8 = 1/v8
    for mask in range(16):
        spins = [1 if (mask >> i) & 1 else -1 for i in range(4)]
        mag = sum(spins)
        pairs = (mag*mag-4)//2
        direct = (z**mag + z**-mag)/2
        require(direct**8 == constant8*u8**pairs*v8**prod(spins),
                "four-corner identity")
        # Direct bond expansion, including the 1/2 center normalization.
        expanded = F(0)
        for star in range(16):
            selected = [spins[i] for i in range(4) if star >> i & 1]
            prob = F(sum(all(s == center for s in selected)
                         for center in (-1, 1)), 2)
            term = prob*z**-4*(z**2-1)**len(selected)
            expanded += term
            if star == 15:
                require(term == 2*(a-1)**2 * (abs(mag) == 4),
                        "all-spoke factor")
        require(expanded == direct, "star expansion")
    # Check the exponent inequality at endpoints (affine in tau)
    # and the signed correction for several rational/integer powers.
    for tau in (F(4, 5), F(1)):
        require(2-tau >= 4*(1-tau), "derivative exponents")
    for tau in (1, 2, 3):
        delta = u8**tau - 2*a**(2*tau) + 1
        require(delta >= 0 and 2*(a**tau-1)**2 + delta == u8**tau-4*a**tau+3,
                "star multiplier")


def main():
    print("PC-12294 | exact finite checks | integer and rational arithmetic")
    print("PASS uniform per-site loss >=", constants())
    print("PASS counts k=2..10", " ".join(str(len(hits(k))) for k in range(2, 11)))
    base, tips, max_q = crossing()
    check_tips(base, tips, 10)
    require(len(base) == 25924 and max_q == 43046721, "witness data")
    print("PASS t = 81 +/- 2^(-100000000) | max central q =", max_q)
    print("PASS sites", len(base), "->", len(base | tips), "| one-neighbor additions", len(tips))
    print("PASS telescoping mask counts (open, closed)", *counts_masks())
    ev, splits, states = finite_ising()
    print("PASS even subgraphs", ev, "| ordered cuts", splits, "| tip environments", states)
    star_checks()
    print("PASS star decomposition and selected bonds | 16 corner states x 16 spoke sets")
    reject("large perturbation", lambda: constants(F(1, 16)), "no positive loss bound")
    reject("second nearest neighbor", lambda: constants(nn=2), "no positive loss bound")
    reject("halve column spacing", lambda: hits(4, 1), "hit outside even columns")
    reject("coarse mesh bracket", lambda: certify_motion(81, 2_000_000, max_q),
           "tiny gap margin")
    reject("omit one site in bulk subtraction", lambda: check_tips(base, tips, 9),
           "actual site count")
    reject("remove supporting site", lambda: check_tips(base-{(0, 80)}, tips, 10),
           "nearest neighbors")
    reject("fill horizontal gap", lambda: check_tips(base | {(1, 81)}, tips, 10),
           "nearest neighbors")
    reject("allow odd subgraphs", lambda: finite_ising(include_odd=True),
           "even-subgraph identity")
    reject("double rooted weights", lambda: finite_ising(root_share=1),
           "seam derivative split")
    reject("reverse four-spin coefficient", lambda: star_checks(reverse_four=True),
           "four-corner identity")
    print("PASS all checks | 10 negative controls rejected")


if __name__ == "__main__":
    main()
