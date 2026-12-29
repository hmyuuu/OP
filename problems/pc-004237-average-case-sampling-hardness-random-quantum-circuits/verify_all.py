"""Exact finite checks for the partial result on PC-4237. Python standard library only."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial
from collections import Counter, defaultdict


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def report(name, count):
    print("PASS  {}  [{}]".format(name, count))


def grid(n, denominator):
    for cuts in combinations(range(denominator + n - 1), n - 1):
        endpoints = (-1,) + cuts + (denominator + n - 1,)
        yield tuple(F(y - x - 1, denominator) for x, y in zip(endpoints, endpoints[1:]))


def tv(a, b):
    require(len(a) == len(b), "dimension")
    return sum(abs(x - y) for x, y in zip(a, b)) / F(2)


def mix(p, d, f):
    return tuple(f * x + (1 - f) * y for x, y in zip(p, d))


def uniform(n):
    return (F(1, n),) * n


def invert(q, d, f, incorrect=False):
    v = tuple(max(F(0), x - (1 - f) * y) for x, y in zip(q, d))
    mass = sum(v)
    require(mass >= f, "accepted mass")
    return tuple(x / (f if incorrect else mass) for x in v)


def check_seeded():
    ncheck = 0
    pgrid = list(grid(3, 4))
    for d, f in product(grid(3, 3), (F(1, 13), F(1, 3), F(4, 5), F(1))):
        for q in pgrid:
            out = invert(q, d, f)
            require(sum(out) == 1 and min(out) >= 0, "probability law")
            for p in pgrid:
                noisy = mix(p, d, f)
                require(f * tv(out, p) <= tv(q, noisy), "seeded coefficient")
                require(tv(mix(q, d, f), noisy) == f * tv(q, p), "reverse scaling")
                ncheck += 1
    report("pointwise inversion and reverse mixing", ncheck)
    for f, eps in product((F(1, 64), F(3, 7), F(1)), (F(1, 100), F(1, 5), F(1, 2))):
        q = uniform(2)
        p = (q[0] + eps, q[1] - eps)
        require(tv(q, mix(p, q, f)) == f * eps, "ambiguous input")
        require(tv(p, p[::-1]) == 2 * eps, "two-target diameter")
        require(tv(invert(q, q, f), p) == eps, "coefficient attained")
    report("sharp two-target instances", 9)


def toeplitz_action(x, m, ell, bits, broken=False):
    ans = 0
    for row in range(ell):
        z = 0
        for col in range(m):
            index = m - 1 - col + (0 if broken else row)
            z ^= ((x >> col) & 1) & ((bits >> index) & 1)
        ans |= z << row
    return ans


def check_hash(m, ell, broken=False):
    size = 1 << (m + ell - 1)
    for x in range(1, 1 << m):
        freq = Counter(toeplitz_action(x, m, ell, b, broken) for b in range(size))
        require(len(freq) == 1 << ell and all(y == size >> ell for y in freq.values()),
                "Toeplitz uniform difference")


def check_counting():
    for m, ell in product(range(1, 6), range(1, 5)):
        check_hash(m, ell)
    report("Toeplitz difference families, all nonzero inputs", 20)
    # Explore both branches of every admissible ambiguous answer.
    def traverse(a, lo, hi):
        if hi == lo + 1:
            require((1 << lo) <= 16 * a and a <= (16 << lo), "power enclosure")
            return 1
        j = (lo + hi) // 2
        yes = 8 * a > (1 << j)
        no = a < (8 << j)
        return (traverse(a, j, hi) if yes else 0) + (traverse(a, lo, j) if no else 0)

    branches = 0
    for m in range(1, 7):
        for s, k in product(range(1, (1 << m) + 1), (1, 2, 16, 32, 128)):
            branches += traverse(s ** k, 0, m * k + 4)
    report("all admissible count bisection leaves", branches)
    tests = 0
    for j in range(1, 9):
        h = F(1, 1 << j)
        midpoints = tuple((2 * i + 1) * h / 2 for i in range(1 << j))
        for z in (F(0), F(3, 17), F(1, 2), F(99, 100), F(1), F(9, 7)):
            acc = sum(v > z for v in midpoints) * h
            require(abs(acc - max(0, 1 - z)) <= h, "midpoint grid")
            cost = F(1)
            for k in range(j + 1):
                scale = 1 << k
                require((1 + F(1, scale)) ** scale >= 2, "multiplicative interval")
                ambiguous = h * sum(abs(v - z) <= F(1, scale) for v in midpoints)
                require(ambiguous <= F(2, scale) + h, "uncertainty width")
                if k < j:
                    cost += 2 * scale * (ambiguous + h)
                tests += 1
            require(cost <= 4 * j + 5, "adaptive work bound")
    report("dyadic comparison and expected stage costs", tests)


# Exact real density matrices. XZ implements conjugation by Y up to phase.
def transpose(a):
    return tuple(zip(*a))


def matmul(a, b):
    cols = transpose(b)
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in cols) for row in a)


def tensor(a, b):
    return tuple(tuple(x * y for x in row for y in other) for row in a for other in b)


def conjugate(u, rho):
    return matmul(matmul(u, rho), transpose(u))


I = ((1, 0), (0, 1))
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
PAULI = (I, X, Z, matmul(X, Z))
ROT = ((F(3, 5), -F(4, 5)), (F(4, 5), F(3, 5)))
CNOT = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0))
GATES = (tensor(ROT, I), CNOT, tensor(ROT, ROT))
SITES = (0, 1, 0)


def depol(rho, site, gamma):
    ops = [tensor(p, I) if site == 0 else tensor(I, p) for p in PAULI]
    twirl = [conjugate(o, rho) for o in ops]
    return tuple(tuple((1 - gamma) * rho[i][j] + gamma * sum(a[i][j] for a in twirl) / 4
                       for j in range(4)) for i in range(4))


def local_output(path, gamma):
    rho = tuple(tuple(F(i == j == 0) for j in range(4)) for i in range(4))
    for gate, site, symbol in zip(GATES, SITES, path):
        p = PAULI[symbol]
        folded = matmul(tensor(p, I) if site == 0 else tensor(I, p), gate)
        rho = depol(conjugate(folded, rho), site, gamma)
    return tuple(rho[i][i] for i in range(4))


def check_signed(gamma, broken=False):
    s = len(GATES)
    a0 = (1 - gamma / 4) / (1 - gamma)
    a1 = (-gamma / 4) / (1 - gamma)
    overhead = ((1 + gamma / 2) / (1 - gamma)) ** s
    amount = [(overhead + 1) / 2, (overhead - 1) / 2]
    raw = [[F(0)] * 4 for _ in range(2)]
    # Suffix dynamic programming for sign conditioning.
    dp = [(F(1), F(0))]
    for _ in range(s):
        pos, neg = dp[-1]
        dp.append((a0 * pos - 3 * a1 * neg, a0 * neg - 3 * a1 * pos))
    require(list(dp[-1]) == amount, "parity recursion")
    for path in product(range(4), repeat=s):
        k = sum(p != 0 for p in path)
        sign = k % 2
        c = a0 ** (s - k) * abs(a1) ** k
        cond = F(1)
        parity = sign
        for j, p in enumerate(path):
            after = parity ^ int(p != 0)
            cond *= (a0 if p == 0 else abs(a1)) * dp[s - j - 1][after] / dp[s - j][parity]
            parity = after
        require(cond * amount[sign] == c, "conditioned path weight")
        for i, prob in enumerate(local_output(path, gamma)):
            raw[sign][i] += c * prob
    require(list(map(sum, raw)) == amount, "path masses")
    ideal = local_output((0,) * s, F(0))
    factor = 1 if broken else -1
    recovered = tuple(x + factor * y for x, y in zip(*raw))
    require(recovered == ideal, "signed local inverse")
    q, d = (tuple(v / mass for v in row) for row, mass in zip(raw, amount))
    require(invert(q, d, 1 / amount[0]) == ideal, "inverse via sampled sign laws")


def check_swaps(n, steps, split=F(2, 5)):
    # The first disjoint layer gives a product of (I + Swap)/20.
    require(n % 2 == 0, "even number of sites")
    state = {tuple(x for v in flags for x in (v, v)): F(1, 20 ** (n // 2))
             for flags in product((0, 1), repeat=n // 2)}
    target = F(2, 2 ** n + 1)
    last = (2 ** n) * sum(state.values())
    for layer in range(1, 2 * steps):
        for j in range(layer % 2, n - 1, 2):
            out = defaultdict(F)
            for flags, c in state.items():
                if flags[j] == flags[j + 1]:
                    out[flags] += c
                else:
                    for v in (0, 1):
                        out[flags[:j] + (v, v) + flags[j + 2:]] += split * c
            state = out
        trace = sum(c * 2 ** (2 * n - sum(flags)) for flags, c in state.items())
        require(trace == 1, "two-copy twirl trace")
        coll = (2 ** n) * sum(state.values())
        require(target <= coll <= last, "swap convergence")
        last = coll
    require(last - target < F(1, 10 ** 8), "finite brickwork residual")


def deficit(p):
    unused = set(range(len(p)))
    cycles = 0
    while unused:
        cycles += 1
        x = min(unused)
        while x in unused:
            unused.remove(x)
            x = p[x]
    return len(p) - cycles


def check_design():
    for t in range(1, 8):
        dim = 1 << (1024 * t * t - 1).bit_length()
        row = sum(F(1, dim ** deficit(p)) for p in permutations(range(t))) - 1
        require(row <= F(1, 1023), "permutation Gram row")
        recurrence = F(1)
        for i in range(t):
            recurrence *= 1 + F(i, dim)
        require(1 + row == recurrence, "cycle enumeration")
    require(F(16 + 16 + 48, 1023) < F(1, 10), "overlap projection slack")
    report("permutation Gram rows and overlap slack", 7)
    for n in (2, 4, 6, 8):
        check_swaps(n, 40)
    report("exact brickwork twirl, 40 steps at each even width 2 to 8", 4)



# Haar integration of small multivariate probability polynomials.
# Index a monomial by the sorted tuple of labels in its product.
def haar(labels, n):
    val = factorial(n - 1)
    for power in Counter(labels).values():
        val *= factorial(power)
    return F(val, factorial(n + len(labels) - 1))


def poly_mul(a, b):
    ans = defaultdict(F)
    for x, cx in a.items():
        for y, cy in b.items():
            ans[tuple(sorted(x + y))] += cx * cy
    return {k: v for k, v in ans.items() if v}


def integral(a, n):
    return sum(v * haar(k, n) for k, v in a.items())


def plus_scaled(a, b, scale):
    for k, v in b.items():
        a[k] += scale * v


def check_haar_kernel(g, flip=False):
    # Asymmetric subkernel on two replies. The test (1-p_i)^3 is bounded.
    n = 5
    w = [{(): (1 - g) / n, (i,): g} for i in range(n)]
    low = [{(i,) * k: F((-1) ** k * comb(3, k)) for k in range(4)} for i in range(n)]
    q = [defaultdict(F) for _ in range(n)]
    kernel = {}
    collision = F(0)
    predicted = F(0)
    for x, y in product(range(n), repeat=2):
        prob = poly_mul(w[x], w[y])
        if x == y:
            collision += integral(prob, n)
        # Keep mass on one fixed label and a tuple-dependent remainder.
        row = [F(0)] * n
        row[0] += F(1, 2)
        row[x] += F(1, 4)
        row[(y + 1) % n] += F((x + 2 * y) % 3, 8)
        kernel[x, y] = tuple(row)
        for i, weight in enumerate(row):
            plus_scaled(q[i], prob, weight)
            predicted += weight * integral(poly_mul(prob, low[i]), n)
    require(collision == (1 - g * g) / n + 2 * g * g / (n + 1), "Haar collisions")
    mean_mass = sum(integral(z, n) for z in q)
    mean_plain = sum(integral(poly_mul(q[i], low[i]), n) for i in range(n))
    require(predicted == mean_plain, "Haar kernel product expansion")
    heavy = [i for i, z in enumerate(q) if n * integral(z, n) ** 2 > 1]
    require(heavy == [0], "heavy coordinate identified")
    mean_adjusted = sum(integral(q[i] if i in heavy else poly_mul(q[i], low[i]), n)
                        for i in range(n))
    require(mean_adjusted >= mean_plain, "heavy label override")
    mu0 = integral(low[0], n)
    mu1 = n * integral(poly_mul({(0,): F(1)}, low[0]), n)
    mug = g * mu1 + (1 - g) * mu0
    require(mu0 == F(n - 1, n + 2) and mu1 == F(n * (n - 1), (n + 2) * (n + 3)),
            "low-test beta integral")
    require(mu0 >= mug, "low-label order")

    # Average input positions and simultaneous label permutations explicitly.
    def sym(x, y, i):
        return sum(kernel[p[a], p[b]][p[i]]
                   for p in permutations(range(n)) for a, b in ((x, y), (y, x))) / (2 * factorial(n))

    obs, unobs = sym(0, 1, 0), sym(0, 1, 2)
    require(obs == sym(0, 1, 1) == sym(3, 0, 0), "permutation on positions")
    require(unobs == sym(3, 4, 1), "unseen label symmetry")
    alpha = 2 * obs
    beta = (n - 2) * unobs
    rep = alpha * mug + beta * mu0
    require(abs(rep - mean_plain) <= collision + F(2, n), "collision replacement")
    require(abs(mean_mass - (alpha + beta)) <= collision, "mass replacement")
    require(rep >= (alpha + beta) * mug, "symmetrized lower bound")
    # An unsymmetrized kernel need not give both observed positions equal mass.
    if flip:
        require(kernel[1, 3][1] == kernel[1, 3][3], "unsymmetrized position equality")


def check_filter():
    # Fejer convolution for the half-circle. The nonconstant term is a
    # rational polynomial divided by pi. Bound pi using elementary 3 < pi < 4.
    # For the full [0,1] range test use a sharper rational interval certified
    # by the alternating arctangent series and the tangent addition formula.
    def atan_bounds(n):
        a = sum(F((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(20))
        return a, a + F(1, 41 * n ** 41)

    l5, u5 = atan_bounds(5)
    l239, u239 = atan_bounds(239)
    lo, hi = 16 * l5 - 4 * u239, 16 * u5 - 4 * l239
    require(F(3141592653589793, 10 ** 15) < lo < hi < F(3141592653589794, 10 ** 15),
            "pi interval")
    count = 0
    for d in (1, 4, 12, 32):
        for index in range(65):
            x = F(index, 32)
            y = 1 - x
            poly = [F(1), y]
            for k in range(2, d + 1):
                poly.append(2 * y * poly[-1] - poly[-2])
            # C_k(y) = cos(k theta). Compute independently via binomial powers.
            for k in range(d + 1):
                direct = sum((-1) ** j * comb(k, 2 * j) * y ** (k - 2 * j) *
                             (1 - y * y) ** j for j in range(1 + k // 2))
                require(direct == poly[k], "Chebyshev recurrence")
            correction = sum(2 * F(d + 1 - k, (d + 1) * k) *
                             (-1) ** (k // 2) * poly[k] for k in range(1, d + 1, 2))
            for pi_bound in (lo, hi):
                p = F(1, 2) + correction / pi_bound
                require(0 <= p <= 1, "Fejer range on interval")
                require(abs(max(1 - x, 0) - (1 - x) * p) <= F(4, d), "weighted filter")
            count += 1
    report("Fejer filter, rational enclosures on a half-circle grid", count)


def exp_negative(c, order=24):
    require(0 <= c <= 1 and order % 2 == 0, "exponential interval input")
    upper = sum((-c) ** k / factorial(k) for k in range(order + 1))
    return upper - c ** (order + 1) / factorial(order + 1), upper


def curve_bounds(f, g, h, broken=False):
    a = f - g if broken else f - (1 - h) * g
    if a <= h:
        return F(0), F(0)
    c = 1 - h / a
    down, up = exp_negative(c)
    return a * down - h, a * up - h


def check_curve_point(f, g, h, broken=False):
    a = f - (1 - h) * g
    low, high = curve_bounds(f, g, h, broken)
    if a <= h:
        require(low == high == 0, "zero-error region")
        return
    c = 1 - h / a
    require(a * c <= f - g, "scaled cutoff")
    for n in (2, 4, 8, 32, 128):
        # Integrate (c-X)_+ by expanding the exact Haar marginal CDF.
        integrated = sum(F((-1) ** (k + 1) * comb(n - 1, k), (k + 1) * n ** k)
                         * c ** (k + 1) for k in range(1, n))
        require(integrated == c - 1 + (1 - c / n) ** n, "finite Haar ramp integral")
        finite = a * integrated
        require(finite <= high and low - finite <= a / n, "Haar limit curve")


def check_full_read():
    settings = [(F(f, 6), F(g, 6), F(h, 8)) for f in range(7)
                for g in range(f + 1) for h in range(9)]
    for f, g, h in settings:
        check_curve_point(f, g, h)
    report("finite Haar integrals and exponential intervals", len(settings))
    count = 0
    for p, f, g, h in product(grid(3, 5), (F(1, 2), F(1)), (F(0), F(1, 3)),
                              (F(0), F(1, 7), F(1, 2), F(1))):
        wg = mix(p, uniform(3), g)
        wf = mix(p, uniform(3), f)
        left = [(1 - h) * x for x in wg]
        needs = [max(F(0), y - x) for x, y in zip(left, wf)]
        recovered = (tuple(x + h * y / sum(needs) for x, y in zip(left, needs))
                     if h else tuple(left))
        require(sum(recovered) == 1 and min(recovered) >= 0, "residual strategy law")
        a = f - (1 - h) * g
        ramp = sum(max(F(0), a * (1 - 3 * z) - h) for z in p) / 3
        require(tv(recovered, wf) == ramp, "matching strategy")
        for other in grid(3, 4):
            require(tv(mix(other, wg, h), wf) >= ramp, "unavoidable excess mass")
            count += 1
    report("comparison with alternative full-read branch laws", count)


def check_adaptive():
    # The initial reply picks the first block, its revealed bit picks the next.
    # No path assigned to j may depend on the bit inside j.
    def run(blocks, reply, coin):
        first = reply
        second = (first + 1 + blocks[first]) % 3
        seen = {first, second}
        if coin and blocks[second]:
            seen = set(range(3))
        skipped = min(set(range(3)) - seen, default=3)
        y = (sum(blocks[k] for k in seen) + coin + reply) % 3
        return skipped, y

    count = 0
    for blocks in product((0, 1), repeat=3):
        for reply, coin in product(range(3), range(2)):
            j, y = run(blocks, reply, coin)
            for i in range(3):
                changed = tuple(bit ^ int(k == i) for k, bit in enumerate(blocks))
                j1, y1 = run(changed, reply, coin)
                require((y if j == i else None) == (y1 if j1 == i else None),
                        "unread block dependence")
                count += 1
    report("adaptive subkernel invariance under unread-bit flips", count)


def check_reply_law(omit_fallback=False):
    # A rational proxy for the upper bound on TV(p,u). Includes the
    # boundary, both branches, and near-unit target fidelity.
    cap = F(2, 5)
    cases = [0, 0]
    for p, f, eps in product(grid(3, 15), (F(1, 31), F(3, 5), F(1)),
                             (F(1, 20), F(1, 3))):
        u = uniform(3)
        d = tv(p, u)
        g = f * (1 - eps / cap)
        target = mix(p, u, f)
        reduced = mix(p, u, g)
        cases[int(d > cap)] += 1
        reply = reduced if d <= cap or omit_fallback else target
        require(tv(reply, target) <= eps * f, "all-instance reply promise")
        require(tv(reply, p) == (1 - f) * d + tv(reply, target), "collinear TV")
        if d == cap:
            require(tv(reply, target) == eps * f, "saturated reply budget")
    require(min(cases) > 0, "both reply branches")
    return sum(cases)


def reject(name, expected, mutation):
    try:
        mutation()
    except AssertionError as exc:
        require(str(exc) == expected, "wrong rejection reason for " + name)
        print("REJECT  " + name + "  [" + expected + "]")
        return
    raise AssertionError("negative control incorrectly accepted: " + name)


def check_negatives():
    q = (F(1), F(0))
    d = uniform(2)
    f = F(1, 4)
    reject("divide clipped law by F", "mass is not one",
           lambda: require(sum(invert(q, d, f, True)) == 1, "mass is not one"))
    p = (F(3, 4), F(1, 4))
    reject("replace coefficient one by 99/100", "two-target obstruction",
           lambda: require(f * tv(invert(d, d, f), p) <= F(99, 100) * tv(d, mix(p, d, f)),
                           "two-target obstruction"))
    reject("repeat the same hash row", "Toeplitz uniform difference",
           lambda: check_hash(3, 2, True))
    reject("add the negative path ensemble", "signed local inverse",
           lambda: check_signed(F(1, 4), True))
    reject("use 1/2 for a mixed swap", "two-copy twirl trace",
           lambda: check_swaps(4, 3, F(1, 2)))
    reject("assume symmetry before averaging", "unsymmetrized position equality",
           lambda: check_haar_kernel(F(2, 3), True))
    reject("omit hG in the curve", "Haar limit curve",
           lambda: check_curve_point(F(1), F(1, 2), F(1, 4), True))
    reject("omit the reply fallback", "all-instance reply promise",
           lambda: check_reply_law(True))


def main():
    print("PC-4237 | deterministic finite checks | exact rationals and intervals")
    check_seeded()
    check_counting()
    for gamma in (F(1, 13), F(1, 4), F(3, 7)):
        check_signed(gamma)
    report("signed noise inversion, all 64 paths per strength", 3)
    check_design()
    for g in (F(0), F(1, 9), F(2, 3), F(1)):
        check_haar_kernel(g)
    report("Dirichlet kernel integration and symmetrization", 4)
    check_filter()
    check_full_read()
    check_adaptive()
    report("approximate replies, promise and collinear TV", check_reply_law())
    check_negatives()
    print("PASS  all positive checks and 8 required rejections")
    print("Scope: finite identities and examples. See proof.md for the asymptotic proof.")


if __name__ == "__main__":
    main()

