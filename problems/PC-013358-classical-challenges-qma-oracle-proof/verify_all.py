#!/usr/bin/env python3
"""Exact finite checks for PC-13358. Standard library only, no file I/O."""
import sys
from fractions import Fraction as F
from itertools import product
from math import factorial

if not __debug__:
    raise SystemExit("Refusing optimized Python. Run without -O or -OO.")


def check(claim, label):
    if not claim:
        raise ArithmeticError(label)


def negative(claim, label):
    # Apply the same assertion to a deliberately invalid statement.
    try:
        check(claim, label)
    except ArithmeticError:
        print("PASS negative control rejected |", label)
        return
    raise RuntimeError("negative control unexpectedly passed: " + label)


def sign(b):
    return 1 - 2 * (b % 2)


def dot(a, b):
    return bin(a & b).count("1") % 2


def matrix(n, fn):
    return [[fn(i, j) for j in range(n)] for i in range(n)]


def mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def combine(a, b, scale=1):
    return matrix(len(a), lambda i, j: a[i][j] + scale * b[i][j])


def times(a, scale):
    return [[scale * x for x in row] for row in a]


def identity(n):
    return matrix(n, lambda i, j: int(i == j))


def mean(items):
    out = times(items[0], 0)
    for item in items:
        out = combine(out, item)
    return times(out, F(1, len(items)))


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def psd(a):
    # Symmetric elimination by Schur complements, including singular pivots.
    d = len(a)
    if any(a[i][j] != a[j][i] for i in range(d) for j in range(i)):
        return False
    w = [[F(x) for x in row] for row in a]
    for i in range(d):
        p = w[i][i]
        if p < 0:
            return False
        if not p:
            if any(w[i][j] for j in range(i + 1, d)):
                return False
            continue
        for j in range(i + 1, d):
            if w[j][i]:
                for k in range(i + 1, d):
                    w[j][k] -= w[j][i] * w[i][k] / p
    return True


def adaptive_povm():
    # Order of bits from low to high: A0, A1, B0, B1.
    # Read A0=j and ask the prover for Bj. Bell-test A1,Bj.
    # Send the Bell label, then the prover reads the other B in X or Z.
    effects, mixed = [], []
    for j, flip, phase, y in product(range(2), repeat=4):
        def coeff(t, u):
            def spectator(v):
                other = (v >> (3 - j)) & 1
                return sign(other * y) if phase else int(other == y)
            return (spectator(t) * spectator(u) *
                    int(((t ^ u) >> (2 + j)) & 1 == 0) * F(1, 1 + phase))

        def amplitude(t):
            a = (t >> 1) & 1
            selected = (t >> (2 + j)) & 1
            other = (t >> (3 - j)) & 1
            if (t & 1) != j or selected != (a ^ flip):
                return 0
            return sign(a * phase) * (sign(other * y) if phase else int(other == y))

        e = matrix(16, lambda t, u: F(amplitude(t) * amplitude(u), 2 * (1 + phase)))
        m = matrix(16, lambda t, u: F(int(t % 4 == u % 4), 8) * coeff(t, u))
        check(psd(e) and trace(e) == 1, "rank-one effect")
        check(psd(combine(times(m, 8), e, -1)), "path domination, q=3")
        effects.append(e)
        mixed.append(m)
    for family in (effects, mixed):
        check(times(mean(family), 16) == identity(16), "POVM normalization")
    print("PASS adaptive domination | 16 outcomes, 4 input qubits, 3 touched")
    negative(psd(combine(times(mixed[0], 4), effects[0], -1)),
             "charging 2 touched qubits in place of 3")


def span(rows):
    out = {0}
    for a in rows:
        out |= {a ^ b for b in out}
    return frozenset(out)


def full(k, r):
    return [rows for rows in product(range(1, 1 << k), repeat=r)
            if len(span(rows)) == 1 << r]


def linear(rows, z):
    return sum(dot(a, z) << j for j, a in enumerate(rows))


def complements(k, m):
    spaces = {span(rows) for rows in full(k, m)}
    others = {span(rows) for rows in full(k, k - m)}
    return {s: [u for u in others if len(u & s) == 1] for s in spaces}


def tests():
    count = pairs = restrictions = 0
    for k in range(1, 4):
        d = 1 << k
        for r in range(1, k + 1):
            R, m = 1 << r, k - r + 1
            matrices = full(k, r)
            comp = complements(k, m)
            for s in comp:
                check(len(comp[s]) == 1 << (m * (k - m)), "complement count")
            for h in range(1, d):
                collisions = sum(linear(a, h) == 0 for a in matrices)
                check(F(collisions, len(matrices)) == F(d // R - 1, d - 1),
                      "hash collision law")
            for a in matrices:
                partners = [b for b in matrices
                            if all(linear(a, row) == 1 << i for i, row in enumerate(b))]
                check(len(partners) == 1 << (r * (k - r)), "dual marginal")
                for b in partners:
                    pairs += 1
                    # Direct Walsh matrix elements of P_X restricted to the Z coset.
                    for target_a, target_b in product(range(R), repeat=2):
                        count += 1
                        zs = [z for z in range(d) if linear(a, z) == target_a]
                        xs = [x for x in range(d) if linear(b, x) == target_b]
                        for z, w in product(zs, repeat=2):
                            numerator = sum(sign(dot(x, z ^ w)) for x in xs)
                            check(R * numerator == d * int(z == w), "projector sandwich")
                    for s, choices in comp.items():
                        u = min((span(a) & s) - {0})
                        failures = 0
                        for ker in choices:
                            restrictions += 1
                            good = any(dot(v, u) and all(dot(v, w) == 0 for w in ker)
                                       for v in span(b))
                            failures += int(not good)
                        check(2 * failures <= len(choices), "accessible anticommutation")
    print("PASS all 1 <= r <= k <= 3 |", pairs, "pairs,", count,
          "coset pairs,", restrictions, "restrictions")
    # Z on coordinate 0, X on coordinate 1. This breaks the duality condition.
    incompatible_claim = sum(sign(dot(x, 2)) for x in range(4)
                             if linear((2,), x) == 0) == 0
    negative(incompatible_claim, "off-diagonal cancellation for commuting checks")


def smoothing():
    # k=2. X codewords |a> R_a|b>, where R_0=I and R_1 is a real rotation.
    # The verifier reads a and the prover reads b without undoing R_a.
    # The successful component has coefficient c_a times |a,b>.
    runs = 0
    for c, s in [(F(1), F(0)), (F(3, 5), F(4, 5)), (F(12, 13), F(5, 13))]:
        check(c * c + s * s == 1, "rotation")
        u, hat = [], []
        for a, b in product(range(2), repeat=2):
            r = [[c, -s], [s, c]] if a else identity(2)
            v = [r[i % 2][b] * int(i // 2 == a) for i in range(4)]
            u.append(v)
            hat.append([v[i] * int(i == 2 * a + b) for i in range(4)])
        check(mul(u, list(zip(*u))) == identity(4), "encoding isometry")
        walsh = matrix(4, lambda x, z: F(sign(dot(x, z)), 2))
        v, w = mul(walsh, u), mul(walsh, hat)
        eps = (1 - c * c) / 2
        loss = sum((v[i][j] - w[i][j]) ** 2 for i, j in product(range(4), repeat=2)) / 4
        check(loss == eps, "Parseval smoothing")
        ds = [matrix(2, lambda a, b: sum(row[2*a+t] * row[2*b+t] for t in range(2)))
              for row in w]
        tau = mean(ds)
        check(trace(tau) == 1 - eps and tau == [[F(1, 2), 0], [0, c*c/2]], "mass")
        upper = times(tau, 2)
        check(all(psd(combine(upper, y, -1)) for y in ds) and trace(upper) <= 2,
              "simultaneous operator bound")
        if c != 1:
            check(mul(ds[0], ds[2]) != mul(ds[2], ds[0]), "noncommuting input")

        def quad(y):
            # Each inverse square root has a common sqrt(2).
            inv = [[1, 0], [0, 1/c]]
            z = mul(inv, y)
            return 2 * trace(mul(z, z))

        avg = sum(map(quad, ds)) / 4
        check(avg <= trace(upper), "collision upper bound")
        for r in (1, 2):
            R = 1 << r
            values = []
            for rows, b in product(full(2, r), range(R)):
                grouped = mean([ds[z] for z in range(4) if linear(rows, z) == b])
                values.append(quad(combine(grouped, tau, -1)))
                runs += 1
            exact = F(R - 1, 3) * (avg - trace(tau))
            check(sum(values) / len(values) == exact <= F(R - 1, 3) * (1 + eps),
                  "affine variance")
    count = 0
    for a, b, x, y, z in product(range(1, 5), range(1, 5), range(4), range(4), range(-3, 4)):
        # Prescribe both positive square roots to keep all arithmetic rational.
        t = [[a, 0], [0, b]]
        f = [[x, z], [z, y]]
        if not psd(f):
            continue
        gap = combine(f, t, -1)
        diff = combine(mul(f, f), mul(t, t), -1)
        g = mul([[F(1, a), 0], [0, F(1, b)]], diff)
        check(trace(mul(gap, gap)) <= trace(mul(g, g)), "square-root inequality")
        count += 1
    print("PASS smoothing and collision identity |", runs, "cosets,", count,
          "matrix square-root inequalities")


def moments():
    h = [[[1, 0], [0, -1]], [[0, 1], [1, 0]],
         [[F(3, 5), F(4, 5)], [F(4, 5), F(-3, 5)]],
         [[F(-5, 13), F(12, 13)], [F(12, 13), F(5, 13)]]]
    k = len(h)
    check(all(mul(y, y) == identity(2) for y in h), "Hermitian reflections")
    for ell in range(1, 7):
        powers = []
        for bits in product((-1, 1), repeat=k):
            total = times(identity(2), 0)
            for y, coeff in zip(h, bits):
                total = combine(total, y, coeff)
            value = identity(2)
            for _ in range(2 * ell):
                value = mul(value, total)
            powers.append(value)
        pairs = factorial(2 * ell) // (2**ell * factorial(ell))
        check(psd(combine(times(identity(2), pairs * k**ell), mean(powers), -1)),
              "noncommutative even moment")
    print("PASS coordinate bound | 4 noncommuting reflections, orders 2 through 12")


def parity_readout():
    # Bare encoding split into one A bit (high bit) and two B bits.
    # In the chosen basis F_h is the diagonal sign of the parity.
    d = 8
    cases = 0
    for labels in (list(range(1, 8)), [4, 5, 6, 7], [1, 2, 7]):
        lam = F(d, len(labels))
        total = [0] * d
        partial = [0] * (d // 2)
        for x in range(d):
            g = [F(sum(sign(dot(h, x ^ y)) for h in labels), len(labels))
                 for y in range(d)]
            check(g[x] == 1, "biased Fourier combination on the intended label")
            total = [t + v*v for t, v in zip(total, g)]
            for b in range(d // 2):
                low, high = g[b], g[b+d//2]
                ident, pauli_z = (low+high)/2, (low-high)/2
                n = ident**2 + pauli_z**2
                check(n == (low**2 + high**2)/2 and max(low**2, high**2) <= 2*n,
                      "Pauli expansion and coefficient bound")
                partial[b] += n
            cases += 1
        check(all(t == lam for t in total + partial), "weighted Parseval bound")
    print("PASS one-bit readout |", cases, "weighted sign combinations on a split encoding")


def log_interval(value):
    # For v>=1, ln(v)=2*atanh((v-1)/(v+1)). Bound the positive tail by a geometric sum.
    check(value >= 1, "log domain")
    x = F(value-1, value+1)
    order = 100
    low = 2 * sum(x**i / i for i in range(1, 2*order, 2))
    rem = 2 * x**(2*order+1) / ((2*order+1)*(1-x*x))
    return low, low + rem


def filter_checks():
    # V=I, k=m=4. R_z is the Z-basis projector. Compute T_z(a) by
    # enumerating all 256 Pauli words modulo their phases, indexed by flip and phase.
    m, d = 4, 16
    w, lam = F(1, 12), F(1, 4)
    c = (1 + 3*w)**m
    t = [sum(w**bin(a | b).count("1") for b in range(d)) for a in range(d)]
    check(sum(t) == c and min(t) > 0, "weighted Pauli sum")
    lmin, lmax = log_interval(1 + c/lam)
    rmin, rmax = log_interval(1 + 1/lam)
    intervals = [log_interval(1 + y/lam) for y in t]
    lo = [left / lmax for left, _ in intervals]
    hi = [right / lmin for _, right in intervals]
    check(lo[0] >= rmax/lmin and max(hi) <= 1 and min(lo) > 0, "filter chord bound")
    check(sum(x*x for x in hi) <= c/(lam*lmax), "filter sum of squares")
    ratio_min, _ = log_interval(1/w)
    for a in range(d):
        for j in range(m):
            b = a ^ (1 << j)
            check(w*t[a] <= t[b] <= t[a]/w, "one-letter conjugation cost")
            # The commutator of a diagonal filter with a flip uses scalar differences.
            check(hi[a] - lo[b] < ratio_min/lmax, "single Pauli filter commutator")
    # Verify the joint averaging law AFTER conditioning on passing the Z test.
    hist = matrix(d, lambda i, j: 0)
    for hz, hx in product(range(1, d), repeat=2):
        if dot(hz, hx) == 1:
            for target, z in product(range(2), range(d)):
                if dot(hz, z) == target:
                    hist[z][z ^ hx] += 1
    check(hist == matrix(d, lambda z, v: 0 if z == v else d//2),
          "uniform distinct labels")
    # An irregular mass vector tests the exact second moment used for exceptional cells.
    mass = [F((i*i + 3*i + 5) % 17, 17) for i in range(d)]
    mu = sum(mass) / d
    halves = [sum(mass[z] for z in range(d) if dot(z, h) == b) * 2 / d
              for h in range(1, d) for b in range(2)]
    check(sum((x-mu)**2 for x in halves)/len(halves) ==
          (sum(x*x for x in mass)/d-mu*mu)/(d-1), "exceptional cell variance")
    print("PASS no-readout filters | 256 Paulis, rational log intervals, 240 ordered label pairs")


def scramble():
    n, N = 4, 16
    terms = [a for a in range(N) if bin(a).count("1") <= 2]
    evaluations = [sum(1 << j for j, a in enumerate(terms) if x & a == a)
                   for x in range(N)]
    # Complex vector with integer real and imaginary parts, normalized via its norm.
    re = [(3*x + 2) % 7 - 3 for x in range(N)]
    im = [(x*x + 4) % 11 - 5 for x in range(N)]
    factor = N * sum(a*a + b*b for a, b in zip(re, im))
    walsh = matrix(N, lambda i, j: sign(dot(i, j)))
    mass = [[] for _ in range(n + 1)]
    fourth = [0] * N
    seeds = 1 << len(terms)
    for seed in range(seeds):
        sx = [sign(dot(v, seed)) for v in evaluations]
        norms = []
        for row in walsh:
            real = sum(a*b*c for a, b, c in zip(sx, row, re))
            imag = sum(a*b*c for a, b, c in zip(sx, row, im))
            norms.append(real**2 + imag**2)
        check(sum(norms) == factor, "unitary norm")
        for i, sq in enumerate(norms):
            fourth[i] += sq**2
        for q in range(n + 1):
            mass[q].append(sum(norms[:1 << q]))
    check(all(x * N*N <= 3 * seeds * factor**2 for x in fourth), "fourth moments")
    for q, samples in enumerate(mass):
        rank = 1 << q
        check(sum(samples)*N == seeds*factor*rank, "first moment of p")
        check(sum(x*x for x in samples)*N*N <= 3*seeds*(factor*rank)**2,
              "second moment of p")
        check(12*sum(2*x*N >= rank*factor for x in samples) >= seeds, "tail of p")
    print("PASS quantum projection | all", seeds, "quadratic sign functions at n=4, all q")
    # Uniform input and only linear phases give a random point mass after Walsh.
    peak = [sum(sign(dot(x, seed)) for x in range(N)) for seed in range(N)]
    negative(F(sum(v**4 for v in peak), N**5) <= F(3, N**2),
             "fourth moment with only linear phases")


def rotation():
    runs = 0
    for power in range(11):
        beta = F(1, 2**power)
        m = 1
        while m*m*beta < 4:
            m *= 2
        for i in range(17):
            p = (beta + (1 - beta)*F(i, 16)) / 2
            a, b, total = F(1), F(0), F(0)
            c, t = 1 - 2*p, p*(1-p)
            # Coordinates (a, b*sqrt(t)) in the projected plane.
            for _ in range(m):
                check(a*a + t*b*b == 1, "rotation norm")
                total += p*(a + (1-p)*b)**2
                a, b = c*a - 2*t*b, 2*a + c*b
            # sin(4m theta) / sin(2 theta) = 2*a*b/2 = a*b.
            check(total/m == F(1, 2) - a*b/(4*m), "finite sine sum")
            check(total/m >= F(3, 8), "random iteration success")
            check((1 - beta/2)**(2 * beta.denominator) < F(1, 2), "projection trials")
            runs += 1
    check(F(1, 12) * F(1, 2)**2 * F(3, 8) == F(1, 128), "completeness constant")
    print("PASS two-reflection search |", runs, "exact parameter cases, gap >= 1/128")


def bounds():
    k, r, q = 128, 32, 32
    loss = F((2**r - 1) * (2**q - 1), 2**k - 1)
    check(loss < F(1, 2**64), "affine bound example")
    # n=128, T=2^10, g=1/4, (11) is tight at q=102 at the level of the inequality.
    threshold = F(1, 4)**2 * 2**128 / (4 * (2**10)**2)
    check(2**101 < threshold == 2**102, "external oracle bound example")
    print("PASS examples | k=128 r=q=32 rejection < 2^-64; n=128 T=1024 g=1/4 needs q>=102")


if __name__ == "__main__":
    print("PC-13358 | finite exact checks | integers and rational numbers")
    adaptive_povm()
    tests()
    smoothing()
    moments()
    parity_readout()
    filter_checks()
    scramble()
    rotation()
    bounds()
    print("PASS all checks | 3 negative controls rejected")

