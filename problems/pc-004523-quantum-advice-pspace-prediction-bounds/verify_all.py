#!/usr/bin/env python3
"""Finite exact checks for PC-004523. Run with python3 -I -B verify_all.py."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

# All numerical comparisons below are integer or rational, without tolerances.
# No dependency on files, random choices, the network or native array packages.
mutations = []


def check(value, reason):
    if not value:
        raise AssertionError(reason)


def reject(name, validator):
    """A mutation has to fail a specific mathematical invariant."""
    try:
        validator()
    except AssertionError as exc:
        mutations.append(name)
        print("  REJECT", name, "-", exc)
    else:
        raise AssertionError("undetected mutation " + name)


def ceil_log(x):
    return (x - 1).bit_length()


def ceildiv(x, y):
    return (x + y - 1) // y


def add(*arrays):
    return tuple(tuple(map(sum, zip(*rows))) for rows in zip(*arrays))


def scale(k, A):
    return tuple(tuple(k * a for a in row) for row in A)


def transpose(A):
    return tuple(zip(*A))


def mul(A, B):
    cols = transpose(B)
    return tuple(tuple(sum(a*b for a, b in zip(row, col)) for col in cols)
                 for row in A)


def ident(d):
    return tuple(tuple(int(i == j) for i in range(d)) for j in range(d))


def power(A, p):
    out = ident(len(A))
    while p:
        if p & 1:
            out = mul(out, A)
        p //= 2
        if p:
            A = mul(A, A)
    return out


def tr(A):
    return sum(row[i] for i, row in enumerate(A))


def block(A, B, C, D):
    return tuple(r+s for r, s in zip(A+C, B+D))


def dilation(A, adjoint=True):
    zero = scale(0, A)
    return block(zero, A, transpose(A) if adjoint else A, zero)


X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
I = ident(2)
O = scale(0, I)
A8 = (X, Z, add(X, I), add(Z, X), I, add(Z, I), X, Z)


def moments():
    # Exhaustive noncommuting trace moments for (3), both signs and p varied.
    check(mul(X, Z) != mul(Z, X), "commuting example")
    sq = add(*(mul(a, a) for a in A8))
    sums = [add(*(scale(e, a) for e, a in zip(signs, A8)))
            for signs in product((-1, 1), repeat=8)]
    vals = []
    for p in range(1, 6):
        lhs = F(sum(tr(power(a, 2*p)) for a in sums), len(sums))
        rhs = (2*p-1)**p * tr(power(sq, p))
        check(lhs <= rhs and (p != 1 or lhs == rhs), "trace moment bound")
        vals.append(lhs)
    # Deliberately use an unweighted variance bound at the fourth moment.
    reject("drop moment growth in (3)",
           lambda: check(vals[1] <= tr(power(sq, 2)), "fourth moment too large"))
    print("PASS matrix trace moments p=1..5 on 256 signings", *vals)


# A binary tower element a+b*u is represented by low and high halves.
@lru_cache(None)
def tower_c(bits):
    return 1 if bits == 1 else tower_c(bits//2) << (bits//2)


@lru_cache(None)
def fm(x, y, bits=4):
    if bits == 1:
        return x & y
    h = bits//2
    low = (1 << h)-1
    a, b = x & low, x >> h
    c, d = y & low, y >> h
    bd = fm(b, d, h)
    const = fm(a, c, h) ^ fm(bd, tower_c(h), h)
    linear = fm(a, d, h) ^ fm(b, c, h) ^ bd
    return const | (linear << h)


def field_eval(coeffs, x, bits=4):
    a = 0
    for c in reversed(coeffs):
        a = fm(a, x, bits) ^ c
    return a


def fields():
    for bits in (1, 2, 4, 8):
        q = 1 << bits
        for a in range(1, q):
            check(len({fm(a, x, bits) for x in range(q)}) == q, "zero divisor")
        c = tower_c(bits)
        t = 0
        for _ in range(bits):
            t ^= c
            c = fm(c, c, bits)
        check(t == 1 and c == tower_c(bits), "trace-one tower")
    print("PASS tower fields of sizes 2, 4, 16, 256 and absolute traces")


def sign_patterns(order):
    # Eight positions embedded in the degree-four field. This is the field
    # choice of Lemma 4 for j=3. Count the actual polynomial seeds.
    count = Counter()
    for coeffs in product(range(16), repeat=order):
        signs = tuple(1 - 2*(field_eval(coeffs, i) & 1) for i in range(8))
        count[signs] += 1
    return count


def stats(signs):
    # q=2, b=1. Keep bucket sums unscaled, and divide squares by q.
    groups = [add(scale(signs[i], A8[i]), scale(signs[i+1], A8[i+1]))
              for i in range(0, 8, 2)]
    deviations = []
    for a, B in enumerate(groups):
        x, y = A8[2*a:2*a+2]
        deviations.append(add(mul(B, B), scale(-1, mul(x, x)), scale(-1, mul(y, y))))
    return (tr(power(groups[0], 4)), tr(power(add(*deviations), 2)),
            tr(power(add(*deviations[:2]), 2)))


def transfer():
    full = {s: stats(s) for s in product((-1, 1), repeat=8)}
    target = tuple(F(sum(column), 256) for column in zip(*full.values()))

    def verify(order):
        counts = sign_patterns(order)
        measured = tuple(F(sum(w * full[s][a] for s, w in counts.items()), 16**order)
                         for a in range(3))
        check(measured == target, "centered energy moment changed")
        return counts

    counts = verify(4)
    for sub in combinations(range(8), 4):
        marginal = Counter()
        for s, weight in counts.items():
            marginal[tuple(s[i] for i in sub)] += weight
        check(len(marginal) == 16 and set(marginal.values()) == {4096},
              "four-coordinate projection")
    check(len(counts) < 256, "test must use limited independence")
    reject("3-wise shifts in place of 4-wise", lambda: verify(3))
    print("PASS 65536 polynomial seeds, 70 four-coordinate marginals,",
          len(counts), "distinct signings, unscaled trace expectations", *target)

    # Non-binary functions. Exhaustively test (5) for q=4 and four labels.
    # Use unnormalized sums for exactness. All means are zero.
    tables = []
    for a, b in zip(A8[::2], A8[1::2]):
        tables.append((a, b, scale(-1, a), scale(-1, b)))
    target_energy = add(*(mul(A, A) for tbl in tables for A in tbl))
    total = O
    for shifts in product(range(4), repeat=4):
        buckets = [add(*(tbl[z ^ y] for tbl, y in zip(tables, shifts)))
                   for z in range(4)]
        check(add(*buckets) == O, "translation centering")
        total = add(total, *(mul(B, B) for B in buckets))
    check(total == scale(256, target_energy), "expected block energy")
    reject("omit the square root normalization in (5)",
           lambda: check(total == scale(64, target_energy), "energy amplified"))
    print("PASS four-label centered matrix shifts, 256 complete shift assignments")


def schedule(K, j, b, confidence):
    h = ceil_log(K)
    threshold = 256*h
    bits = steps = 0
    while j >= 2*max(threshold, b):
        r = (j+1)//2
        p = ceildiv(4096*K, r)
        # Exponents and squared inequalities avoid logarithmic approximation.
        check(p*r >= 4096*K and p <= 8192*K, "moment order")
        check(8*ceil_log(8*p) + j <= 4*(j-r), "independent variance hypothesis")
        check(32*ceil_log(50*p) <= r, "bucket norm threshold")
        check(8*ceil_log(200*K*p*p)+r <= 4*(r//2), "interval energy threshold")
        cost = 4*p*(1 << ceil_log(max(j, b)))
        check(cost <= 131072*K, "shift seed budget")
        bits += cost
        j = r
        steps += 1
    p = confidence if b <= threshold else ceildiv(64*confidence, b)
    check(1 <= p <= confidence, "terminal moment")
    if steps:
        check(16*ceil_log(4*p) <= 7*j, "terminal variance hypothesis")
    if b > threshold:
        check(p*b >= 64*confidence, "large alphabet tail")
    bits += 2*p*(1 << ceil_log(max(j, b)))
    check(bits <= 140000*K*h, "seed budget")
    return steps


def arithmetic():
    check(2*(200*8192**2)**2 <= 2**70, "energy coefficient")
    check(640**2 <= 16**7, "supremum coefficient")
    check(35+3*4 <= 32*4, "energy exponent at h=4, slopes 3 and 32")
    check(16+4+1 <= 96*4, "variance exponent at h=4, slopes 1 and 96")
    check(5**8 < 8*4**8, "geometric series for sampler")
    check(2*31**32 < 32**32, "lazy walk decay")
    check(F(4000, 8192)+F(1, 8) < 1, "sampler error sum")
    check(F(32, 256) < F(1, 3), "decoding probability")
    cases = deep = 0
    for i in range(4, 34):
        for K in (2**i, 2**i+1, 2**(i+1)-1):
            for j in (0, K//3, K-1, K):
                for b in (1, min(K, 256*ceil_log(K)), min(K, 256*ceil_log(K)+1), K):
                    for confidence in (16, K):
                        deep = max(deep, schedule(K, j, b, confidence))
                        cases += 1
    # All counts are in log coordinates, even for astronomical N.
    for n in (1024, 1025, 16383, 16384, 16385, 10**6, 2**48):
        a = ceil_log(16*n)
        d = n//(8*a)
        check(a*d >= n//16+1 and n-1-2*a*(d+1) >= ceildiv(n, 2), "code dimensions")
        check(8*d*((1 << a)-1) < 1 << (2*a), "line degree")
        for s in (n, n**2, n**5):
            ell = ceil_log(64*s)
            K = 1 << ceil_log(2048*s*ell)
            wires = n+2*(3*s+1)
            gate = 128*(ell+2) + 2 + 3*ceil_log(wires)
            check(2*s*gate+ceil_log(wires) <= K, "grid enumeration")
            check(klimit(n, s, ell, K) < 100*K*K, "trace width")
    print("PASS", cases, "shift schedules, maximum", deep, "reductions,",
          "grid, coding, sampler and width inequalities")


def klimit(n, s, ell, K):
    # Log upper bound covering both sides of (10).
    return 3*s+2 + K*(4*s*ell + 22 + ceil_log(K) + 2*n)



def rot(a, b):
    return ((a, -b), (b, a))


def weighted(terms):
    return add(*(scale(w, A) for w, A in terms))


def convex():
    # Realification of two complex gates. Gate 1 is diag(1,i) times
    # a real rotation, gate 2 is a real rotation. Round to a 1/128 grid.
    def embed(A, B=O):
        return block(A, scale(-1, B), B, A)

    phase = embed(((1, 0), (0, 0)), ((0, 0), (0, 1)))
    obs = embed(Z)
    exact = embed(rot(F(3, 5), F(4, 5)))
    U = mul(exact, mul(phase, exact))

    def cross(G, H):
        return mul(transpose(G), mul(obs, H))

    def corners(num):
        lo, rem = divmod(128*num, 5)
        return ((F(5-rem, 5), F(lo, 128)), (F(rem, 5), F(lo+1, 128)))

    grid = []
    for (w, a), (v, b) in product(corners(3), corners(4)):
        check(a*a+b*b <= F(3, 2)**2, "retained norm")
        grid.append((w*v, embed(rot(a, b))))
    check(weighted(grid) == exact, "convex representation")
    paths = [(w*v, mul(A, mul(phase, B))) for (w, A), (v, B) in product(grid, repeat=2)]
    check(weighted(paths) == U, "path average")
    target = cross(U, U)
    check(target != ident(4) and mul(target, target) == ident(4), "measurement")
    check(weighted((w*v, cross(A, B)) for (w, A), (v, B) in product(paths, repeat=2))
          == target, "two independent products")
    shared = weighted((w, cross(A, A)) for w, A in paths)
    reject("reuse the ket rounding for the bra",
           lambda: check(shared == target, "biased measurement matrix"))
    print("PASS two complex gates, 16 rounded products, 256 ordered pairs")


def trace_bits(base, depth, width, imaginary=None, floor_carry=True):
    # Cache repeated requests only for this small reference experiment.
    # Section 5.2 explicitly recomputes them for the space bound.
    d = len(base)

    imag = imaginary if imaginary is not None else scale(0, base)
    # A component is either the real part (0) or the imaginary part (1).
    @lru_cache(None)
    def entry(h, i, j, part, k):
        if h == 0:
            return ((base, imag)[part][i][j] >> k) & 1
        carry = 0
        for col in range(k+1):
            val = carry
            for a in range(d):
                for r in range(col+1):
                    for left in (0, 1):
                        right = left ^ part
                        bit = entry(h-1, i, a, left, r) * entry(h-1, a, j, right, col-r)
                        val += -bit if left and right else bit
            carry = val//2 if floor_carry or val >= 0 else -((-val)//2)
        return val & 1

    value = carry = 0
    for k in range(width):
        val = carry + sum(entry(depth, i, i, 0, k) for i in range(d))
        carry = val//2
        value += (val & 1) << k
    entry.cache_clear()
    return value


def trace_checks():
    A = ((-4, 2), (7, 1))
    T = dilation(A)
    check(power(T, 2) == block(mul(A, transpose(A)), O, O, mul(transpose(A), A)),
          "dilation square")
    reject("omit adjoint in dilation",
           lambda: check(power(dilation(A, False), 2) == power(T, 2), "wrong positive square"))
    check(tr(power(T, 3)) == 0, "odd powers cancel")
    reject("certify using odd trace",
           lambda: check(tr(power(T, 3)) >= abs(A[1][0])**3, "large singular value invisible"))
    exact = tr(power(T, 8))
    check(trace_bits(T, 3, 32) == exact < 2**32, "high power trace")
    imaginary = ((0, 3), (-3, 0))
    real = ((-2, 1), (1, 1))
    doubled = block(real, scale(-1, imaginary), imaginary, real)
    target = tr(power(doubled, 4))//2
    check(trace_bits(real, 2, 20, imaginary) == target, "Gaussian integer squaring")
    reject("truncate a negative carry toward zero",
           lambda: check(trace_bits(real, 2, 20, imaginary, False) == target,
                         "Gaussian integer trace changed"))
    reject("compare with too few residue bits",
           lambda: check(trace_bits(T, 3, 12) == exact, "comparison wrapped"))
    print("PASS real and Gaussian integer traces reconstructed by columns", exact, target)


def inverse(x):
    check(x != 0, "division by zero")
    return next(y for y in range(1, 16) if fm(x, y) == 1)


def line_decode(samples, degree, errors):
    # Solve the homogeneous evaluation equations for U and E in GF(16).
    nu = degree+errors+1
    cols = nu+errors+1
    rows = []
    for x, b in samples:
        row = [1]
        for _ in range(nu-1):
            row.append(fm(row[-1], x))
        rows.append(row+[fm(b, v) for v in row[:errors+1]])
    pivots = []
    for j in range(cols):
        i = len(pivots)
        pivot = next((k for k in range(i, len(rows)) if rows[k][j]), None)
        if pivot is None:
            continue
        rows[pivot], rows[i] = rows[i], rows[pivot]
        a = inverse(rows[i][j])
        rows[i] = [fm(a, x) for x in rows[i]]
        for k in range(len(rows)):
            if k != i and rows[k][j]:
                m = rows[k][j]
                rows[k] = [x ^ fm(m, y) for x, y in zip(rows[k], rows[i])]
        pivots.append(j)
    free = next(j for j in range(cols) if j not in pivots)
    sol = [0]*cols
    sol[free] = 1
    for i, j in enumerate(pivots):
        sol[j] = rows[i][free]
    U, E = sol[:nu], sol[nu:]
    deg = max(i for i, c in enumerate(E) if c)
    quot = [0]*(degree+1)
    for j in range(nu-1, deg-1, -1):
        if U[j]:
            q = fm(U[j], inverse(E[deg]))
            check(j-deg <= degree, "quotient degree")
            quot[j-deg] = q
            for k in range(deg+1):
                U[j-deg+k] ^= fm(q, E[k])
    check(not any(U), "nonzero interpolation remainder")
    return tuple(quot)


def code_checks():
    # Toy field, not the large parameters in Theorem 1. Four grid values
    # are Boolean. Their degree-at-most-three extension is found by search.
    truth = (1, 1, 0, 1)
    P = next(c for c in product(range(16), repeat=4)
             if tuple(field_eval(c, x) for x in range(4)) == truth)
    table = tuple(field_eval(P, x) for x in range(16))
    words = [tuple(fm(b, y) & 1 for y in range(16)) for b in range(16)]
    check(all(sum(i != j for i, j in zip(x, y)) == 8
              for x, y in combinations(words, 2)), "binary distance")

    def bit(c, z, y, v):
        mask = v & ((z+y+1) & 1)
        return mask ^ (c & words[table[z]][y])

    check(tuple(bit(1, x, 1, 0) for x in range(4)) == truth, "grid answers")
    for z, y, v in product(range(16), range(16), range(2)):
        check(bit(0, z, y, v) ^ bit(1, z, y, v) == words[table[z]][y], "mask cancellation")
    reject("ask twice at the same control bit",
           lambda: check(bit(0, 0, 1, 1) ^ bit(0, 0, 1, 1) == words[table[0]][1],
                         "lost grid bit"))

    def uniform(w_values, offsets):
        for t in range(1, 16):
            for slot in range(16):
                population = Counter((c, 2 ^ fm(t, w), slot ^ shift, v)
                                     for w, shift, v, c in product(w_values, offsets,
                                                                  range(2), range(2)))
                check(len(population) == 1024 and set(population.values()) == {1},
                      "nonuniform query marginal")

    uniform(range(16), range(16))
    reject("exclude the zero direction", lambda: uniform(range(1, 16), range(16)))
    reject("fix the Hadamard row ordering", lambda: uniform(range(16), [0]))

    # Exhaustive bad-symbol supports through the allowed radius. Values
    # of the errors are deterministic nonzero field elements.
    tried = 0
    for num in range(4):
        for bad in combinations(range(1, 16), num):
            samples = [(t, table[t] ^ (t if t in bad else 0)) for t in range(1, 16)]
            check(line_decode(samples, 3, 3) == P, "line interpolation")
            tried += 1
    # End-to-end pairs and nearest word decoding, all toy directions.
    for x0, direction in product(range(4), range(16)):
        samples = []
        for t in range(1, 16):
            z = x0 ^ fm(direction, t)
            received = []
            for y in range(16):
                v = (t+y) & 1
                err = (y < 3) if t > 3 else (fm(y, 1) & 1)
                received.append(bit(0, z, y, v) ^ bit(1, z, y, v) ^ int(err))
            b = min(range(16), key=lambda i: sum(x != y for x, y in zip(received, words[i])))
            samples.append((t, b))
        check(line_decode(samples, 3, 3)[0] == truth[x0], "coupled decoder")
    print("PASS GF(16) decoder,", tried, "error supports, 64 full reconstructions,",
          "240 uniform slots per side")



def toy_search():
    """Small exact search using actual controlled 1-qubit advice tests.

    u = (z,y,v), with 2+2+1 bits. Restrict the search to 16 positions v=1.
    Use toy thresholds chosen to be nonvacuous, not the theorem's constants.
    """
    def payload(i):
        z, y = divmod(i, 4)
        return fm(y, z ^ 1, 2) & 1

    # Each gate below is either the identity or a controlled swap of
    # the two basis states on the advice qubit, possibly with sign.
    def gate(j, c, i):
        if j == 0:
            return I
        if j == 1:
            return X if c else Z
        if j == 2:
            return Z if i & 1 else X
        if j == 3:
            return mul(X, Z) if payload(i) & c else I
        return X if (i//4 + c) % 2 else I

    pairs = list(product(range(5), repeat=2))
    coefficients = []
    for left, right in pairs:
        arrays = []
        for i in range(16):
            parts = [mul(transpose(gate(left, c, i)), mul(Z, gate(right, c, i)))
                     for c in (0, 1)]
            arrays.append(add(parts[0], scale((-1)**payload(i), parts[1])))
        coefficients.append(arrays)

    def tests(seed):
        signs = [1-2*(field_eval(seed, i) & 1) for i in range(16)]
        for arrays in coefficients:
            T = dilation(add(*(scale(e, B) for e, B in zip(signs, arrays))))
            yield tr(power(T, 4))

    limit = 4 * 8**4
    failed = 0
    for seed in product(range(16), repeat=4):
        if all(v <= limit for v in tests(seed)):
            break
        failed += 1
    check(0 < failed < 16**4, "nontrivial mask search")
    reject("accept the all-zero seed without testing",
           lambda: check(max(tests((0, 0, 0, 0))) <= limit, "toy trace limit violated"))
    # Check diagonal circuits against the explicit truth table including v=0.
    for j in range(5):
        for state in ((1, 0, 1), (0, 1, 1), (3, 4, 5)):
            a, b, den = state
            correlation = 0
            slice_sum = 0
            for c, i, v in product((0, 1), range(16), (0, 1)):
                label = (v & field_eval(seed, i)) ^ (c & payload(i))
                u, w = mul(gate(j, c, i), ((a,), (b,)))
                term = (-1)**label*(u[0]**2-w[0]**2)
                correlation += term
                if not v:
                    slice_sum += term
            # Diagonal test T has ||T||^4 <= Tr(T^4).
            check((correlation-slice_sum)**4 <= limit*den**8, "advice expectation")
    print("PASS toy mask seed", seed, "after", failed, "failures, 25 ordered tests,",
          "15 circuit-state comparisons")


def sampler_checks():
    # The lazy graph on a small torus. Verify its restricted spectral
    # upper bound by positive definiteness of 31/32 I - P + J/16.
    size = 4
    dim = size**2
    P = []
    for x, y in product(range(size), repeat=2):
        dest = [(x, y)]*8
        for i, direction in product((0, 1), (1, -1)):
            dest += [((x+direction*(2*y+i)) % size, y),
                     (x, (y+direction*(2*x+i)) % size)]
        row = Counter(a*size+b for a, b in dest)
        P.append(tuple(F(row[i], 16) for i in range(dim)))
    P = tuple(P)
    check(P == transpose(P) and all(sum(row) == 1 for row in P), "lazy transition")
    Q = [[F(31*(i == j), 32)-P[i][j]+F(1, 16) for j in range(dim)] for i in range(dim)]
    for k in range(dim):
        check(Q[k][k] > 0, "restricted spectral bound")
        for i in range(k+1, dim):
            for j in range(k+1, dim):
                Q[i][j] -= Q[i][k]*Q[k][j]/Q[k][k]
    # Compare forward thinning with backwards reconstruction.
    stages = [(9, 5), (5, 3), (3, 0)]

    def suffix(row, group, before, after):
        return (row*7 + group*3 + before) % (1 << (before-after))

    for row in range(8):
        cols = list(range(512))
        for before, after in stages:
            cols = [cols[(g << (before-after)) | suffix(row, g, before, after)]
                    for g in range(1 << after)]
        index = 0
        for before, after in reversed(stages):
            index = (index << (before-after)) | suffix(row, index, before, after)
        check(cols == [index], "backwards sublist reconstruction")
    print("PASS lazy 4 by 4 torus via 16 exact pivots and implicit walk selection")


def benchmark():
    # All four coefficients in GF(4) enumerate a uniform evaluation vector.
    hist = Counter(tuple(1-2*(field_eval(seed, i, 2) & 1) for i in range(4))
                   for seed in product(range(4), repeat=4))
    check(len(hist) == 16 and set(hist.values()) == {16}, "four independent signs")
    functions = list(product((-1, 1), repeat=4))
    for f in functions:
        values = [sum(a*b for a, b in zip(h, f)) for h in hist]
        second = F(sum(x*x for x in values), len(values))
        fourth = F(sum(x**4 for x in values), len(values))
        check(second == 4 and fourth == 3*4**2-2*4, "benchmark moments")
        check(F(sum(map(abs, values)), len(values))**2 >= F(4, 3), "absolute mean")
    print("PASS classical fourth-moment benchmark for all 16 four-sign targets")


def main():
    print("PC-004523 | Partial Result | finite exact checks")
    moments()
    fields()
    transfer()
    arithmetic()
    convex()
    trace_checks()
    code_checks()
    toy_search()
    sampler_checks()
    benchmark()
    check(len(mutations) >= 5, "mutation coverage")
    print("PASS all finite checks,", len(mutations), "negative controls rejected")
    print("Asymptotic arguments require review of proof.md.")


if __name__ == "__main__":
    main()

