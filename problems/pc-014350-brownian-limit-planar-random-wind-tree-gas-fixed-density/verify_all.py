"""Finite exact checks for PC-14350. No inputs or file access.
The general probabilistic and geometric arguments are in proof.md.
"""
from fractions import Fraction as Q
from itertools import combinations, product


def require(condition, name):
    if not condition:
        raise AssertionError(name)


def reject(name, test):
    try:
        test()
    except AssertionError as err:
        require(err.args == (name,), "unexpected rejection mode")
        print("REJECT", name)
        return
    raise AssertionError("undetected mutation " + name)


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def mul(a, r):
    return a[0] * r, a[1] * r


def norm(a):
    return max(abs(a[0]), abs(a[1]))


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def intercept(p, signs):
    return p[0] * signs[0] - p[1] * signs[1]


def flip(signs, axis):
    s, t = signs
    return (-s, t) if axis == 0 else (s, -t)


def bracket(x):
    return x - (x + Q(1, 2)) // 1


def strip_check(m, k=2, r=2):
    d, nu = 2, Q(3, 5)
    length = 32 * d / nu
    K = 3 + (r + 2 * (d + 1)) / (nu * length)
    gap = m - k * (2 + 4 * K)
    require(gap > 0 and gap**2 > (12 * k)**2 * m * K, "strip cover bound")
    return K


def make_table(m, u=Q(3, 5), w=Q(4, 5)):
    require(m >= 2 and m % 2 == 0, "cap sign parity")
    require(u*u + w*w == 1 and min(u, w) > 0, "speed")
    L = 64 / min(u, w)
    size = 1/u, 1/w
    ax, ay = size
    c = [L*i*i/(8*m) for i in range(m+1)]
    cap = (c[m], m*L + ay/2)
    left, right = [], []
    for i in range(m):
        delta = c[i+1]-c[i]
        require(0 < delta < L/4, "row slope")
        for sign, row in [(1, right), (-1, left)]:
            p = ((c[i]+c[i+1]+sign*(L+ax))/2,
                 i*L + (L+sign*delta)/2)
            row.append(p)
            require(3*L/8 <= p[1]-i*L <= 5*L/8, "vertical clearance")
            require(norm(sub(p, (c[i], i*L))) <= L, "strip padding")
        require(c[i]-left[i][0]-ax/2 >= 3*L/8, "left clearance")
        require(right[i][0]-ax/2-c[i+1] >= 3*L/8, "right clearance")
        require((right[i][0]-left[i][0])*u > 2, "within-row gap")
    tab = [(Q(0), -ay/2)] + right + [cap] + left[::-1]
    ell = [(0, 1)] + [(1, 0)]*m + [(0, -1)] + [(-1, 0)]*m
    require(3*L*w/8 > 2 and 3*L/8-ay/2 > 2, "cross-row gap")
    require(all(norm(sub(z, tab[i-1])) < 2*L
                for i, z in enumerate(tab)), "search radius")
    n = len(tab)
    up = [i+1 if i % 2 == 0 else n-1-i for i in range(m)]
    down = [n-1-i if i % 2 == 0 else i+1 for i in reversed(range(m))]
    order = up + [m+1] + down + [0]
    require(sorted(order) == list(range(n)), "complete circuit")
    return tab, ell, order, size, L


def mask(table, noise=Q(0), correction=-1):
    """Use noncentral seeds and distinct marks in the positive event."""
    tab, ell, order, size, L = table
    n = len(tab)
    eps = Q(1, 1000*n)
    step = eps / (100*n)
    seeds = [plus(p, mul(((i*7+3) % 11-5, (i*5+1) % 13-6), step/8))
             for i, p in enumerate(tab)]
    marks = [Q(1, 2) + ((3*i+1) % 17-8)*eps/1000 for i in range(n)]
    out, G = [], (0, 0)
    for i in range(n):
        j = (i+1) % n
        G = plus(G, ell[i])
        diff = sub(sub(seeds[i], tab[i]), sub(seeds[j], tab[j]))
        require(norm(diff) < Q(1, 10*n), "arrow tolerance")
        require(sum(map(abs, G)) <= n, "cumulative correction")
        value = marks[i] - marks[j] + correction*dot(G, diff)
        value += noise if i == 0 else 0
        require(bracket(value) == value, "unwrapped marks")
        out.append(plus(seeds[i], mul(ell[i], value)))
        require(norm(sub(out[i], tab[i])) < eps, "tube tolerance")
    require(G == (0, 0), "cyclic primitives")
    e = sum(dot(ell[i], sub(out[i], tab[i])) for i in range(n))
    require(e == noise, "mask telescoping")
    return out, ell, order, size, L


def entry(p, signs, z, size):
    """Exact line-box slab intersection. Return time, axis (2 at corner)."""
    low = tuple((z[i]-p[i])*signs[i] - size[i]/2 for i in (0, 1))
    high = tuple(low[i]+size[i] for i in (0, 1))
    tau = max(low)
    if tau > min(high):
        return None
    axis = 2 if tau == min(high) or low[0] == low[1] else int(low[1] > low[0])
    return tau, axis


def next_hit(p, signs, tab, size):
    found = []
    for i, z in enumerate(tab):
        hit = entry(p, signs, z, size)
        if hit is not None and hit[0] > 0:
            found.append((hit[0], i, hit[1]))
    if not found:
        return None
    found.sort()
    require(len(found) == 1 or found[0][0] < found[1][0], "unique next hit")
    return found[0]


def increment(z, signs, size, axis, horizontal=1):
    if axis == 0:
        return -2*signs[0]*z[0] + size[0]
    return horizontal*(2*signs[1]*z[1] - size[1])


def circuit(table, noise=Q(0), scan=True, laps=1, horizontal=1,
            drift=-2, swap=False, ideal=False):
    tab, ell, order, size, L = table
    if swap:
        order = order[:]
        order[0], order[1] = order[1], order[0]
    # Start on the bottom with outgoing q=0. The origin is L/8 along this line.
    b = tab[0][1] + size[1]/2
    p = (b, b)
    signs = (1, 1)
    for lap in range(laps):
        total = 0
        for h, target in enumerate(order):
            if scan:
                hit = next_hit(p, signs, tab, size)
                require(hit is not None and hit[1] == target, "first-hit order")
                tau, j, axis = hit
            else:
                j = target
                hit = entry(p, signs, tab[j], size)
                require(hit is not None, "supporting intersection")
                tau, axis = hit
            require(axis != 2 and tau > 1, "regular contact")
            if lap == h == 0:
                require(b < L/8 < b + tau, "marked start")
            require(ell[j][axis] == (1-2*axis)*signs[axis], "inward face")
            old_q = intercept(p, signs)
            p = plus(p, mul(signs, tau))
            error = abs(p[1-axis]-tab[j][1-axis])
            require(error < Q(1, 4), "interior margin")
            if ideal:
                require(error == 0, "midpoint contact")
            expected = old_q + increment(tab[j], signs, size, axis, horizontal)
            signs = flip(signs, axis)
            require(intercept(p, signs) == expected, "reflection formula")
            total += tau
        require(signs == (1, 1) and p[1] == b, "return section")
        require(p[0]-b == drift*(lap+1)*noise, "drift coefficient")
        if ideal:
            require(total == (len(tab)-2)*L, "period")


def all_graphs():
    """Test every partial functional graph with up to four vertices.
    Work over F_2, so maximal row rank certifies a nonzero integer minor.
    """
    count, subsets, dependent = 0, 0, 0
    for n in range(1, 5):
        for to in product(range(-1, n), repeat=n):
            count += 1
            rows = [(1 << i) ^ (0 if j < 0 else 1 << j)
                    for i, j in enumerate(to)]
            cycles = set()
            for start in range(n):
                path, v = [], start
                while v != -1 and v not in path:
                    path.append(v)
                    v = to[v]
                if v >= 0:
                    cycles.add(sum(1 << j for j in path[path.index(v):]))
            for S in range(1 << n):
                subsets += 1
                contains = any(C & S == C for C in cycles)
                dependent += int(contains)
                xor = {0}
                for i in range(n):
                    if (S >> i) & 1:
                        xor |= {x ^ rows[i] for x in xor}
                require((len(xor) < (1 << S.bit_count())) == contains, "row rank")
            for C in cycles:
                j = (C & -C).bit_length()-1
                rows[j] |= 1 << (n+j)
            require(full_rank(rows), "noise lifts cycles")
    return count, subsets, dependent


def full_rank(rows):
    xor = {0}
    for row in rows:
        xor |= {x ^ row for x in xor}
    return len(xor) == (1 << len(rows))


def cycle_rank(add_noise=True, shortcut=False):
    n = 6
    rows = [(1 << i) ^ (1 << ((i+1) % n)) for i in range(n)]
    if shortcut:
        rows[2] = (1 << 2) ^ 1
    require(all(full_rank(rows[:i]+rows[i+1:]) for i in range(n)),
            "no shorter cycle")
    require(not full_rank(rows), "cycle dependence")
    if add_noise:
        rows[0] |= 1 << n
    require(full_rank(rows), "bottom noise")


def trace(p, signs, tab, size):
    word = []
    for _ in range(200):
        hit = next_hit(p, signs, tab, size)
        if hit is None:
            return word, None, p, signs
        tau, j, axis = hit
        p = plus(p, mul(signs, tau))
        if axis == 2:
            return word, j, p, signs
        word.append((j, axis, signs))
        signs = flip(signs, axis)
    raise AssertionError("unexpected long test word")


def scatter(omit=False):
    """Recover all singular inputs by reverse ray shooting, independently
    shoot intervals forward, and integrate their lengths against hit count.
    """
    size = Q(5, 3), Q(5, 4)
    # Deliberately close visible projections from two separated obstacles.
    tab = [(Q(0), Q(0)), (Q(4), Q(4)-Q(1, 300)),
           (Q(-15, 4), Q(43, 10)), (Q(-67, 10), Q(-48, 10)),
           (Q(69, 10), Q(-17, 5))]
    require(all(max(abs(a-b)/s for a, b, s in zip(x, y, size)) > 2
                for x, y in combinations(tab, 2)), "finite table gap")
    by_sign = {s: {} for s in product((-1, 1), repeat=2)}
    for end_sign in by_sign:
        for j, z in enumerate(tab):
            for corner in [(-1, -1), (-1, 1), (1, -1)]:
                p = tuple(z[i]+end_sign[i]*corner[i]*size[i]/2 for i in range(2))
                word, stop, last, out = trace(p, mul(end_sign, -1), tab, size)
                require(stop is None, "no test connection")
                inc = mul(out, -1)
                q = intercept(last, inc)
                require(q not in by_sign[inc], "unique singular history")
                by_sign[inc][q] = (j, p, len(word))
    if omit:
        rays = by_sign[(1, 1)]
        del rays[min(rays)]
    count = sum(map(len, by_sign.values()))
    require(count == 12*len(tab), "visible corner total")
    flux = 0
    near, hmax = 0, 0
    for inc, rays in by_sign.items():
        def shoot(q):
            return trace((-100*inc[0], (-100-q)*inc[1]), inc, tab, size)
        for q, (j, p, h) in rays.items():
            word, stop, end, _ = shoot(q)
            require((stop, end, len(word)) == (j, p, h), "reverse ray identity")
        keys = sorted(rays)
        for q in [keys[0]-10, keys[-1]+10]:
            require(shoot(q)[:2] == ([], None), "empty tail")
        for a, b in zip(keys, keys[1:]):
            words = []
            for i in [1, 2, 3]:
                word, stop, end, out = shoot(a+(b-a)*i/4)
                require(stop is None, "regular interval")
                words.append(word)
            require(words[0] == words[1] == words[2], "constant word")
            h = len(words[0])
            require(max(rays[a][2], rays[b][2]) <= h, "endpoint count")
            if b-a < Q(1, 4):
                near += 1
                require(rays[a][0] != rays[b][0], "distinct test endpoint centers")
            flux += h*(b-a)
            hmax = max(hmax, h)
    require(near > 0 and flux == 4*len(tab)*sum(size), "integrated flux")
    return count, near, hmax, flux


def virtual_start(mutate=False):
    """Test the single visible corner case in the close-ray lemma,
    including a negative signed first flight and 28 reflections.
    """
    tab, _, _, size, _ = make_table(2)
    tab = [(x+Q(i**3, 1500), y+Q((i+4)**2, 1500)) for i, (x, y) in enumerate(tab)]
    q1, q2 = Q(603, 1000), Q(641, 1000)
    s = (-1, -1)
    launch = lambda q: (500, 500+q)
    word, j, B, f = trace(launch(q1), s, tab, size)
    short, k, C, _ = trace(launch(q2), s, tab, size)
    require((len(word), j, len(short), k) == (28, 5, 0, 1), "singular pair")
    visible = []
    for z in tab:
        for i, l in [(-1, -1), (-1, 1), (1, -1)]:
            p = (z[0]-i*size[0]/2, z[1]-l*size[1]/2)
            if q1 <= intercept(p, s) <= q2:
                visible.append(p)
    require(visible == [C], "unique projection")
    tau = next_hit(launch(q1), s, tab, size)[0]
    delay = tau - (500-C[0])
    require(delay == q1-q2 < 0, "virtual flight")
    A = C[0], C[0]+q1

    def signed_times(a):
        t = [f[i]*B[i]-s[i]*a[i] for i in range(2)]
        for b, axis, inc in word:
            t[axis] += 2*inc[axis]*tab[b][axis] - size[axis]
        return t
    original = signed_times(A)
    physical = signed_times(C)
    require(original[0] == original[1] > 1, "signed times")
    require(abs(physical[0]-physical[1]) == q2-q1, "near equality")
    coeff = [[0, 0] for z in tab]
    offsets = [0, 0]
    for h, pt, direction, sign in [(k, C, s, -1), (j, B, f, 1)]:
        for axis in range(2):
            v = sign*direction[axis]*(1-2*axis)
            coeff[h][axis] += 2*v
            offsets[axis] += 2*v*(pt[axis]-tab[h][axis])/size[axis]
    for h, axis, incoming in word:
        coeff[h][axis] += 4*incoming[axis]*(1-2*axis)
        offsets[axis] -= 2*(1-2*axis)
    if mutate:
        offsets[0] += 1
    vals = [v for pair in coeff for v in pair]
    require(any(vals) and max(map(abs, vals+offsets)) <= 8*len(word)+8, "form bounds")
    require(all(Q(x).denominator == 1 for x in vals+offsets), "integrality")
    value = sum(dot(z, row) for z, row in zip(tab, coeff)) + dot(size, offsets)
    require(value == 2*(physical[0]-physical[1]), "affine certificate")
    return delay, abs(value)


def scales(power_loss=False):
    # Enumerate ordered lists of J candidate word classes, including zero
    # as padding, and check the existence and flanks of a long block.
    J, D, B = 4, 6, 10000
    H, S = 0, 0
    for _ in range(3):
        nxt = B*(H+1)**(D-int(power_loss))
        require(Q((17*(H+1))**D, nxt) <= Q(17**D, B), "slab cancellation")
        H, S = nxt, D*S+1
        require(H+1 <= (2*B)**S, "scale envelope")
    patterns = 0
    for words in product(range(J+2), repeat=J):
        if J+1 not in words:
            continue
        gap = next((i for i in range(1, J+1) if i not in words), None)
        require(gap is not None, "scale gap")
        padded = (0,) + words + (0,)
        a = b = padded.index(J+1)
        while padded[a-1] > gap:
            a -= 1
        while padded[b+1] > gap:
            b += 1
        require(max(padded[a-1], padded[b+1]) < gap, "short flanks")
        require(min(padded[a:b+1]) > gap and b-a+1 <= J, "long block")
        patterns += 1
    return patterns


def lifetime(factor=1):
    table = make_table(2)
    tab, ell, order, size, L = table
    n = len(tab)
    eps = Q(1, 1000*n)
    T = 10**6
    a = Q(1, 64*(T+2))
    require(2*(T+2)*a <= Q(1, 8), "cumulative drift")
    margin = Q(1, 8)+(2*n+2)*eps
    require(margin < Q(1, 4) and 3*L/8 > 2*margin+2, "flight time")
    # Extremal values of the other n-1 normal errors suffice by affinity.
    for signs in product((-1, 1), repeat=n-1):
        err = [sign*eps/(4*n) for sign in signs]
        lo, hi = -sum(err)-a, -sum(err)+a
        require(-eps < lo < hi < eps, "bottom support")
        require((hi-lo)/(2*eps) == factor*a/eps, "exit probability")
        for end in [lo, hi]:
            errors = [end] + err
            shifted = [plus(z, mul(l, t)) for z, l, t in zip(tab, ell, errors)]
            circuit((shifted, ell, order, size, L), sum(errors))
    for j in range(1, 41):
        mass = sum(Q(1, 2**(i+1)) for i in range(j, 41)) + Q(1, 2**41)
        require(mass == Q(1, 2**j), "noise mixture tail")
    return a/eps


def mixing():
    # Propagate the two coefficients in (13), then bound the full-record
    # recurrence by the product term plus the sum of separation errors.
    x, y = Q(1), Q(0)
    for m in range(1, 129):
        x, y = x/2, y/2 + 1
        require(x == Q(1, 2**m) and y == 2*(1-x), "binary recursion")
    for j in range(2, 2049):
        m = (j*j-1).bit_length()
        require(2**(m-1) < j*j <= 2**m, "sampling depth")
    for q in [Q(1, 7), Q(5, 13), Q(11, 12)]:
        base, factor = q, Q(0)
        for a in range(2, 65):
            base, factor = base*q, factor*q+1
            require(base == q**a and factor <= a-1, "separated events")


def main():
    print("PC-14350 | finite exact checks | integers and rationals")
    print("scattering: singular=%d close_pairs=%d longest_word=%d flux=%s" % scatter())
    print("virtual flight=%s absolute form=%s" % virtual_start())
    print("ordered scale patterns with short flanks=%d" % scales())
    print("reference conditional bottom probability at T=1000000: %s" % lifetime())
    print("graphs=%d subsets=%d cycle-containing=%d" % all_graphs())
    cycle_rank()
    for triple in [(3, 4, 5), (5, 12, 13), (12, 5, 13)]:
        a, b, c = triple
        for m in [2, 4, 6, 12]:
            table = make_table(m, Q(a, c), Q(b, c))
            circuit(table, ideal=True)
            circuit(mask(table), laps=2)
            z = Q(1, 10**8)
            circuit(mask(table, z), noise=z, laps=5)
    print("all-obstacle first-hit scans: 12 templates x 8 laps passed")
    m = 2048
    K = strip_check(m)
    large = make_table(m)
    circuit(large, scan=False, ideal=True)
    circuit(mask(large), scan=False, laps=2)
    print("strip witness: k=2 r=2 d=2 m=%d K=%s faces=%d" % (m, K, len(large[0])))
    print("large template: row clearances, midpoint period and perturbed closure passed")
    small = make_table(6)
    reject("visible corner total", lambda: scatter(omit=True))
    reject("affine certificate", lambda: virtual_start(mutate=True))
    reject("exit probability", lambda: lifetime(factor=2))
    reject("slab cancellation", lambda: scales(power_loss=True))
    reject("cap sign parity", lambda: make_table(5))
    reject("strip cover bound", lambda: strip_check(128))
    reject("first-hit order", lambda: circuit(small, swap=True))
    reject("reflection formula", lambda: circuit(small, horizontal=-1))
    reject("mask telescoping", lambda: mask(small, correction=1))
    z = Q(1, 10**8)
    reject("drift coefficient", lambda: circuit(mask(small, z), z, drift=-1))
    reject("no shorter cycle", lambda: cycle_rank(shortcut=True))
    reject("bottom noise", lambda: cycle_rank(add_noise=False))
    print("PASS | 12 negative controls rejected | finite checks only")


if __name__ == "__main__":
    main()
