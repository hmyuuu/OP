"""Finite checks for PC-001616. No data files, network, floating point or workers."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt


class Mismatch(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Mismatch(message)


def equal(left, right, message):
    if left != right:
        raise Mismatch(f"{message} ({left!r} versus {right!r})")


def reject(label, test, reason):
    # Only the expected mathematical discrepancy qualifies as a rejection.
    try:
        test()
    except Mismatch as exc:
        require(str(exc).startswith(reason), f"unexpected failure of {label}: {exc}")
        print(f"  REJECT  {label}")
        return
    raise RuntimeError(f"undetected mutation: {label}")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def norm2(a):
    return sum(x*x for x in a)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def wedge(a, b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i, j in combinations(range(len(a)), 2))


def divisors(n):
    return [k for k in range(1, n+1) if n % k == 0]


def phi(n):
    return sum(gcd(i, n) == 1 for i in range(n))


def make_shells(dim, maximum):
    b = isqrt(maximum)
    shells = {i: [] for i in range(1, maximum+1)}
    for x in product(range(-b, b+1), repeat=dim):
        m = norm2(x)
        if 0 < m <= maximum:
            shells[m].append(x)
    return shells


def difference_counts(shell):
    return Counter(sub(a, b) for a in shell for b in shell)


def histogram(d):
    # Histogram by squared length with separate first and second multiplicities.
    p, q = Counter(), Counter()
    for h, count in d.items():
        k = norm2(h)
        p[k] += count
        q[k] += count*count
    return p, q


def unpaired_by_length(m, shell, d, correction=3):
    n = len(shell)
    p, q = histogram(d)
    equal(p[0], n, "zero multiplicity")
    equal(sum(p.values()), n*n, "ordered pairs")
    equal(p[4*m], n, "diameters")
    equal(sum(k*v for k, v in p.items()), 2*m*n*n, "first chord moment")
    dim = len(shell[0])
    equal(dim*sum((2*m-k)**2*v for k, v in p.items()),
          4*m*m*n*n, "second chord moment")
    x = Counter()
    for h, v in d.items():
        k = norm2(h)
        if k:
            require(k % 2 == 0 and k <= 4*m, "chord range")
            equal(v % 2, int(k == 4*m), "diameter parity")
            x[k] += max(0, v*v-2*v)
    equal(sum(x.values()), sum(q.values())-3*n*n+correction*n, "paired correction")
    for k in p:
        if k:
            equal(q[k], 2*p[k]+x[k]-n*int(k == 4*m), "short-side identity")
    return +x


def direct_zero_sums(shell):
    # Three free entries and membership for the fourth, independent of d(h).
    points = set(shell)
    total = 0
    x = Counter()
    for a, b, c in product(shell, repeat=3):
        u = add(a, b)
        last = neg(add(u, c))
        if last in points:
            total += 1
            if neg(a) not in (b, c, last):
                x[norm2(u)] += 1
    return total, x


def frames(dim, maximum, flip=False):
    # Enumerate directly in the three SIDE variables. No shell input.
    vectors = make_shells(dim, 4*maximum)
    pool = [(u, k) for k, items in vectors.items() for u in items]
    result = defaultdict(Counter)
    for u, i in pool:
        perp = [(v, j) for v, j in pool if i+j < 4*maximum and dot(u, v) == 0]
        for v, j in perp:
            for w, k in perp:
                if i+j+k > 4*maximum or dot(v, w):
                    continue
                s = add(add(u, v), w)
                if any(t % 2 for t in s):
                    continue
                a = tuple(t//2 for t in s)
                b, c, d = sub(u, a), sub(v, a), sub(w, a)
                if flip:
                    b = add(u, a)
                equal(add(add(a, b), add(c, d)), (0,)*dim, "inverse zero sum")
                m = norm2(a)
                equal([norm2(x) for x in (b, c, d)], [m]*3, "inverse norms")
                equal(4*m, i+j+k, "inverse scale")
                result[m][i] += 1
    return result


def four_count(m, omit=False):
    return 8*sum(k for k in divisors(m) if omit or k % 4)


def test_shells(dim, maximum, small, frame_cap):
    shells = make_shells(dim, maximum)
    via_frames = frames(dim, frame_cap)
    count = total_n = total_x = total_q = 0
    for m, shell in shells.items():
        if dim == 4:
            equal(len(shell), four_count(m), "four-square formula")
        if m % (4 if dim == 3 else 8) == 0:
            equal(set(shell), {add(x, x) for x in shells[m//4]}, "dilation")
        if not shell:
            require(m > frame_cap or not via_frames[m], "spurious frame")
            continue
        d = difference_counts(shell)
        x = unpaired_by_length(m, shell, d)
        q = sum(v*v for v in d.values())
        if m <= small:
            direct, direct_x = direct_zero_sums(shell)
            equal(direct, q, "direct energy")
            equal(direct_x, x, "direct unpaired histogram")
        if m <= frame_cap:
            equal(via_frames[m], x, "independent side enumeration")
        count += 1
        total_n += len(shell)
        total_x += sum(x.values())
        total_q += q
    print(f"d={dim} m=1..{maximum} nonempty={count} points={total_n} "
          f"quadruples={total_q} unpaired={total_x}")
    print(f"  direct through {small}, independent frames through {frame_cap}, "
          f"all length histograms agree")
    return shells


def weighted_test(shell):
    # Four different signed multipliers. Direct convolution versus Wick expansion.
    weights = [{a: (dot(a, s) % 3)-1 for a in shell}
               for s in ((1, 0, 0), (1, 1, 0), (0, 1, 2), (2, 0, 1))]
    def conv(i, j):
        ans = Counter()
        for a, b in product(shell, repeat=2):
            ans[add(a, b)] += weights[i][a]*weights[j][b]
        return ans
    def pairing(i, j):
        return sum(weights[i][a]*weights[j][neg(a)] for a in shell)
    left, right = conv(0, 1), conv(2, 3)
    raw = sum(v*right[neg(h)] for h, v in left.items())
    wick = sum(pairing(0, i)*pairing(j, k) for i, j, k in
               ((1, 2, 3), (2, 1, 3), (3, 1, 2)))
    x = unpaired_by_length(norm2(shell[0]), shell, difference_counts(shell))
    require(abs(raw-wick) <= sum(x.values())+3*len(shell), "weighted Wick bound")
    return raw-wick


def congruence_count(d, drop_two=False):
    if d % 4 == 0 and not drop_two:
        return 0
    n = d*d
    for p in divisors(d):
        if len(divisors(p)) == 2:
            n = n//(p*p)*(p*p-1)
    return n


def kernel_test(a, d, power=None):
    dim = len(a)
    require(norm2(a) % d == 0 and gcd(*a, d) == 1, "kernel input")
    ker = [b for b in product(range(d), repeat=dim) if dot(a, b) % d == 0]
    good = {b for b in ker if all(z % d == 0 for z in wedge(a, b))}
    equal(good, {tuple(t*x % d for x in a) for t in range(d)}, "kernel scalars")
    equal(len(ker), d**(dim-1), "kernel size")
    equal(len(ker), len(good)*d**(dim-2 if power is None else power), "kernel index")
    equal(sum(gcd(*b, d) == 1 for b in good), phi(d), "unit multiples")


def test_lattices():
    for d in range(1, 33):
        n = sum(norm2(a) % d == 0 and gcd(*a, d) == 1
                for a in product(range(d), repeat=3))
        equal(n, congruence_count(d), "primitive residue formula")
    cases = [((1, 1, 1), 3), ((2, 2, 1), 9), ((1, 3, 0), 10),
             ((1, 2, 3), 14), ((1, 1, 1, 1), 4), ((1, 1, 2, 0), 6),
             ((1, 2, 2, 0), 9), ((1, 1, 1, 3), 12)]
    for a, d in cases:
        kernel_test(a, d)
    pairs = 0
    for dim, cap in ((3, 18), (4, 8)):
        shells = make_shells(dim, cap)
        vs = [a for shell in shells.values() for a in shell if gcd(*a) == 1]
        for a, b in product(vs, repeat=2):
            if dot(a, b):
                continue
            minors = wedge(a, b)
            g = gcd(*minors)
            equal(norm2(minors), norm2(a)*norm2(b), "orthogonal Gram determinant")
            equal(gcd(norm2(a), norm2(b)) % g, 0, "minor divisibility")
            equal(sum(phi(d) for d in divisors(g)), g, "content by totients")
            if dim == 4:
                # Dual coordinates ordered 01,02,03,12,13,23, up to an overall sign.
                i, j, k, l, p, q = minors
                dual = tuple(t//g for t in (q, -p, l, k, -j, i))
                equal(gcd(*dual), 1, "primitive dual")
                equal(norm2(dual)*g*g, norm2(a)*norm2(b), "complement area squared")
                for v in (a, b):
                    contraction = [0]*4
                    for (s, t), z in zip(combinations(range(4), 2), dual):
                        contraction[s] -= v[t]*z
                        contraction[t] += v[s]*z
                    equal(contraction, [0]*4, "complement contraction")
            pairs += 1
    print(f"primitive residues d=1..32, modular kernels={len(cases)}, "
          f"orthogonal primitive pairs={pairs}")


def parity_sum(h, omit=False):
    # Multiply each term of the divisor expansion (18) by |h|.
    result = 0
    for q in divisors(gcd(*h)):
        z = tuple(x//q for x in h)
        if omit or q % 2 == 0 or sum(z) % 2 == 0:
            result += phi(q)
    equal(result, gcd(*h) if norm2(h) % 2 == 0 else 0, "plane parity")


def exp_neg(x):
    """Enclose exp(-x) using alternating series, followed by outward squaring."""
    require(x >= 0, "negative exponent input")
    k = 0
    while x > Q(1, 2):
        x /= 2
        k += 1
    term = value = Q(1)
    for j in range(1, 25):
        term *= -x/j
        value += term
    lo, hi = value-term, value
    denominator = 10**28
    for _ in range(k):
        lo = Q((lo*lo*denominator).__floor__(), denominator)
        hi = Q((hi*hi*denominator).__ceil__(), denominator)
    require(0 < lo <= hi <= 1 and hi-lo < Q(1, 10**24), "interval width")
    return lo, hi


def gaussian(m, shell, t2, scale=4):
    # D(T) by the chord histogram, then independently by centered tensor moments.
    n = len(shell)
    p, q = histogram(difference_counts(shell))
    e_lo, e_hi = exp_neg(4*t2)
    k_lo = (1-e_hi)/(scale*t2)
    k_hi = (1-e_lo)/(scale*t2)
    low, high = -n*n*k_hi, -n*n*k_lo
    variance_lo = variance_hi = Q()
    for h2, count in p.items():
        a, b = exp_neg(t2*h2/m)
        low += count*a
        high += count*b
        if h2:
            variance_lo += q[h2]*a
            variance_hi += q[h2]*b
    z = 2*t2
    dot_counts = Counter(dot(a, b) for a, b in product(shell, repeat=2))
    part, coeff = Q(0), Q(1)
    for j in range(81):
        moment = Q(sum(v*w**j for w, v in dot_counts.items()), m**j)
        excess = moment - (Q(n*n, j+1) if j % 2 == 0 else 0)
        require(0 <= excess <= n*n, "centered tensor norm")
        part += coeff*excess
        coeff *= z/(j+1)
    # The remaining ratio is at most z/82.
    tail = coeff*n*n/(1-z/82)
    a, b = exp_neg(z)
    lo2, hi2 = a*part, b*(part+tail)
    require(max(low, lo2) <= min(high, hi2), "Gaussian interval overlap")
    require(low > 0 and high-low < Q(1, 10**17), "Gaussian excess resolution")
    x = unpaired_by_length(m, shell, difference_counts(shell))
    # Multiplying the finite variance comparison by N^2 avoids any normalization drift.
    bound = 2*high+sum(x.values())+3*n
    require(variance_hi-2*n*n*k_lo <= bound and 2*n*n*k_hi-variance_lo <= bound,
            "finite Gaussian variance bound")
    return low, high


def ball_constant(cubic=Q(1, 16)):
    area = 2-Q(3, 4)*2+cubic*4
    equal(3*area, Q(9, 4), "ball constant")


def exponent_checks(variance_decay=Q(2)):
    # Exact power comparisons, before the arbitrarily small losses.
    require(Q(1, 4)-Q(1, 40) >= Q(2, 10), "small T loss")
    q4_scale = 4*(Q(3, 2)-Q(1, 2))-3
    tail_power = 4+variance_decay-q4_scale
    equal(tail_power, 5, "tail exponent")
    equal(Q(6, 2)+Q(6-tail_power, 2), Q(7, 2), "six-sum exponent")
    a, b = Q(1, 10), Q(9, 20)
    d = a/4
    require(a+Q(11, 20) < 1, "third direction fits")
    require(max(a+2*d-Q(3, 2)*b, a+d-b, 2*d-b/2, a+2*d-b) < 0,
            "lower bound error powers")
    equal(3+4*Q(1, 8), Q(7, 2), "short-vector exceptional power")


def quadratic_sums():
    # Histograms of exponents in the squared Gauss sum. For difference t
    # each linear congruence class has gcd(2at,q) preimages.
    checks = 0
    for q in range(1, 19):
        for a, h in product(range(q), repeat=2):
            if gcd(a, q) != 1:
                continue
            phases = [(a*b*b+h*b) % q for b in range(q)]
            direct = Counter((i-j) % q for i in phases for j in phases)
            predicted = Counter()
            exceptions = 0
            for t in range(q):
                step = gcd(2*a*t, q)
                if step == q:
                    exceptions += 1
                first = (a*t*t+h*t) % step
                for k in range(first, q, step):
                    predicted[k] += step
            equal(direct, predicted, "complete sum multiplicities")
            equal(exceptions, gcd(2, q), "noncancelling differences")
            checks += 1
    return checks


def multiply(p, q):
    out = [Q(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def derivative(p):
    return [i*p[i] for i in range(1, len(p))]


def test_wronskian(curvatures, omit_factor=False):
    # Solve (P U')' + P U = 0 formally with two independent initial data.
    p = [Q(1)]
    for curvature in curvatures:
        p = multiply(p, [1, curvature])
    def solve(initial):
        u = list(map(Q, initial))
        for j in range(12):
            value = multiply(p, u)[j]
            for k in range(1, min(len(p), j+2)):
                value += (j+1)*p[k]*(j+2-k)*u[j+2-k]
            u.append(-value/((j+1)*(j+2)))
        return u
    u, v = solve((1, 0)), solve((0, 1))
    w = [a-b for a, b in zip(multiply(u, derivative(v)), multiply(v, derivative(u)))]
    coeff = w if omit_factor else multiply(p, w)
    equal(coeff[0], 1, "Wronskian normalization")
    require(not any(coeff[1:13]), "Wronskian conservation")


def main():
    print("PC-001616 | exact finite checks only | integers and rational intervals")
    s = test_shells(3, 64, 14, 6)
    test_shells(4, 16, 5, 2)
    errors = [weighted_test(shell) for shell in s.values() if shell]
    print(f"signed Wick tests={len(errors)} raw error range=[{min(errors)},{max(errors)}]")
    test_lattices()
    for h in product(range(-7, 8), repeat=3):
        if any(h):
            parity_sum(h)
    print("affine-plane parity and totient expansion: 3374 nonzero differences")
    trials = 0
    for m in (1, 2, 3, 5, 9, 14, 17, 26, 41):
        for t2 in (Q(1, 4), Q(1), Q(4)):
            gaussian(m, s[m], t2)
            trials += 1
    ball_constant()
    exponent_checks()
    print(f"Gaussian two-way enclosures={trials} width<10^-17; ball and exponents agree")
    cases = ((1, 2), (-1, 1), (0, 0), (2, 2, 2), (-2, 1, 3), (0, -1, 0))
    for curvatures in cases:
        test_wronskian(curvatures)
    print(f"quadratic phase histograms={quadratic_sums()}; "
          f"Wronskian checks={len(cases)} through degree 12")
    print("Negative controls (a surviving mutation aborts the run)")
    reject("subtract 2N instead of 3N",
           lambda: unpaired_by_length(3, s[3], difference_counts(s[3]), 2),
           "paired correction")
    reject("wrong sign in inverse frame", lambda: frames(3, 3, True), "inverse zero sum")
    reject("ignore primitive obstruction modulo four",
           lambda: equal(congruence_count(4, True), 0, "primitive residue formula"),
           "primitive residue formula")
    reject("use index d in rank three",
           lambda: kernel_test((1, 1, 1, 1), 4, 1), "kernel index")
    reject("ignore odd difference obstruction", lambda: parity_sum((1, 0, 0), True),
           "plane parity")
    reject("include divisors divisible by four",
           lambda: equal(four_count(4, True), len(make_shells(4, 4)[4]), "four-square formula"),
           "four-square formula")
    reject("double the Gaussian spherical average",
           lambda: gaussian(5, s[5], Q(1), 2), "Gaussian interval overlap")
    reject("double the ball overlap cubic term", lambda: ball_constant(Q(1, 8)),
           "ball constant")
    reject("weaken the variance decay by one power",
           lambda: exponent_checks(Q(1)), "tail exponent")
    reject("drop the normal-coordinate volume factor",
           lambda: test_wronskian((1, 2), True), "Wronskian conservation")
    print("PASS | 10/10 mutations rejected | asymptotic arguments require proof review")


if __name__ == "__main__":
    main()
